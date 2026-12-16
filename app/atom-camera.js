import {useContext} from "react";
import {PanMode} from "./studio";
import {setDragMode,molecularKit,fitMolecule,initialView,projectTags,atomTags,placeStick} from "./molecular-engine";
import { useEffect, useRef, useState, useMemo } from "react";
import LookStick from "./look-stick";
import {animateTrial} from "./approach-trial";
import {AttackNote,CanvasNote} from "./canvas-note";
import {MoleculeName,resolveName} from "./molecule-name";
import {hoveredCompound} from "./reaction-bonds.mjs";
import {aromaticSegments} from "./aromatic-bonds";
import { SVGRenderer } from "three/addons/renderers/SVGRenderer.js";
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

const vector = p => new THREE.Vector3(...p);

// Choose a single up reference that stays away from the sightline throughout
// this atom pair's trajectory. Seeking to a frame gives the same camera pose.
function referenceUp(frames, eye, aim) {
  if (eye < 0) return new THREE.Vector3(0,1,0);
  const directions = frames.map(f => vector(f[1][aim]).sub(vector(f[1][eye])).normalize());
  const axes = [[0,1,0],[0,0,1],[1,0,0]].map(vector);
  const alignment = axis => Math.max(...directions.map(d => Math.abs(d.dot(axis))));
  return axes.reduce((best,axis) => alignment(axis)<alignment(best) ? axis : best);
}

export function Scene({inline=false,row, signs, t, eye, aim, zoom, clouds, contacts, onPick, onBond, onTrial, trial, pinned, resetKey, highlighted, children}) {
  const pan=useContext(PanMode);
  const host = useRef(null), state = useRef(null);
  const refresh=useRef(null);
  const [hover,preview]=useState(null);
  const cursor=useRef(null);
  const [hitAtom,setHitAtom]=useState(null);
  const compound=hoveredCompound(row,t,hitAtom?.index);
  useEffect(()=>{
    const m=row.molecules;
    if(m)for(const structure of [m.substrate,m.reagent,m.acid,m.cation,row.smiles].filter(Boolean))resolveName(structure);
  },[row]);
  const point=row.teachingPoints?.find(p=>p.frame===t);
  const shown=hover??pinned;
  useEffect(()=>preview(null),[point,eye]);
  function anchor(container){
    const camera=state.current?.camera;
    const path=point?.approaches?.[shown];
    const segment=path?[path.start,path.stop]:point?.arrows?.[shown-(point?.approaches?.length??0)];
    if(!camera || !segment)return null;
    const p=vector(segment[0]).lerp(vector(segment[1]),.5).project(camera);
    if(Math.abs(p.z)>1)return null;
    return {x:(1+p.x)*container.clientWidth/2,y:(1-p.y)*container.clientHeight/2};
  }
  const gesture = useRef(null);
  const heading = useRef(null);
  useEffect(()=>{ heading.current=null; },[eye,aim,resetKey]);
  const [software,useSoftware] = useState(false);
  const up = useMemo(()=>referenceUp(row.frames,eye,aim),[row,eye,aim]);
  useEffect(()=>{
    const container=host.current;
    let renderer;
    if(!software){
      try { renderer=new THREE.WebGLRenderer({antialias:true,alpha:true}); }
      catch { useSoftware(true); return; }
    }else renderer=new SVGRenderer();
    const lost=e=>{e.preventDefault();useSoftware(true);};
    renderer.domElement.addEventListener("webglcontextlost",lost);
    renderer.setPixelRatio(Math.min(window.devicePixelRatio,2));
    container.appendChild(renderer.domElement);
    const scene=new THREE.Scene();
    const camera=new THREE.PerspectiveCamera(42,1,.025,1000);
    const controls=new OrbitControls(camera,renderer.domElement);
    controls.enableZoom=!inline;
    const endpoints=row.frames.flatMap(f=>f[1].map(vector));
    for(const point of row.teachingPoints??[]){
      for(const path of point.approaches??[])endpoints.push(vector(path.start));
      for(const [from] of point.arrows??[])endpoints.push(vector(from));
    }
    const home=new THREE.Box3().setFromPoints(endpoints).getCenter(new THREE.Vector3());
    const direction=initialView({start:row.frames[0][1],end:row.frames.at(-1)[1]});
    controls.target.copy(home);
    camera.position.copy(home).add(direction);
    controls.minDistance=.3;
    controls.update();
    const kit=molecularKit(scene,{software});
    const geometry=kit.ball;
    const symbols=row.frames[0][0].map(s=>s.replace(/[+-]/g,""));
    const tags=atomTags(container,symbols);
    const sticks=[];
    const halo=new THREE.MeshBasicMaterial({color:0x78b9d6,transparent:true,opacity:.12,depthWrite:false});
    const selectionMaterial=new THREE.MeshBasicMaterial({color:0x6749a9,side:THREE.BackSide});
    const atoms=[], halos=[];
    for(const [i,label] of row.frames[0][0].entries()){
      const symbol=label.replace(/[+-]/g,"");
      const atom=kit.atom(symbol);
      const selection=new THREE.Mesh(geometry,selectionMaterial);
      selection.scale.setScalar(1.45);selection.visible=false;atom.add(selection);
      const cloud=new THREE.Mesh(geometry,halo);
      cloud.scale.setScalar(row.radii[i]);
      atoms.push(atom);halos.push(cloud);scene.add(cloud);
    }
    function segments(color,dashed){
      const material=dashed ? new THREE.LineDashedMaterial({color,dashSize:.1,gapSize:.06}) : new THREE.LineBasicMaterial({color});
      const line=new THREE.LineSegments(new THREE.BufferGeometry(),material);
      scene.add(line);
      return line;
    }
    const lines=[segments(0xaa681a,true),segments(0xab312e,true)];
    // A centerline through the camera projects to a point. Hollow tubes
    // give incident bonds visible width while leaving the sightline open.
    const incident=new THREE.Group();
    const tube=new THREE.CylinderGeometry(.045,.045,1,10,1,true);
    const solid=new THREE.MeshBasicMaterial({color:0x475961,side:THREE.DoubleSide});
    const forming=new THREE.MeshBasicMaterial({color:0xaa681a,side:THREE.DoubleSide});
    scene.add(incident);
    const markers=new Map();
    const ghost=new THREE.Mesh(new THREE.SphereGeometry(.31,12,8),new THREE.MeshBasicMaterial({color:0xab312e,wireframe:true}));
    const clash=new THREE.Mesh(geometry,new THREE.MeshBasicMaterial({color:0xcf473d,transparent:true,opacity:.28,depthWrite:false}));
    ghost.visible=clash.visible=false;scene.add(ghost,clash);
    for(const point of row.teachingPoints??[]){
      const group=new THREE.Group();
      for(const [i,[from,to]] of (point.arrows??[]).entries()){
        const direction=vector(to).sub(vector(from));
        const length=direction.length();
        const arrow=new THREE.ArrowHelper(direction.normalize(),vector(from),length,0x08796b,.32,.21);
        arrow.line.userData.approach=arrow.cone.userData.approach=(point.approaches?.length??0)+i;
        group.add(arrow);
      }
      for(const [i,path] of (point.approaches??[]).entries()){
        const direction=vector(path.stop).sub(vector(path.start));
        const length=direction.length();
        const arrow=new THREE.ArrowHelper(direction.normalize(),vector(path.start),length,0xab312e,.40,.30);
        arrow.line.material.dispose();
        arrow.line.material=new THREE.LineDashedMaterial({color:0xab312e,dashSize:.12,gapSize:.08});
        arrow.line.computeLineDistances();
        arrow.line.userData.approach=arrow.cone.userData.approach=i;
        group.add(arrow);
      }
      group.visible=false; scene.add(group); markers.set(point.frame,group);
    }
    const badge=document.createElement("span");
    badge.className="centerBadge"; badge.hidden=true; container.appendChild(badge);
    const transferTags=[];
    const chargeTags=new Map();
    function updateCharges(signs){
      signs.forEach((sign,i)=>{
        if(!sign && !chargeTags.has(i))return;
        if(!chargeTags.has(i)){
          const tag=document.createElement("span");
          tag.className="chargeSign";
          tag.dataset.charge=i;
          container.appendChild(tag);
          chargeTags.set(i,tag);
        }
        chargeTags.get(i).textContent=sign;
      });
    }
      const siteTags=[[row.cameraAtoms["leaving group"],"Leaving group"],[row.cameraAtoms.nucleophile,"Nucleophile"]];
      if(row.cameraAtoms.base!==undefined)siteTags.push([row.cameraAtoms.target,"β-H"],[row.cameraAtoms.base,"Base"]);
      if(row.cameraAtoms["proton acceptor"]!=null)siteTags.push([row.cameraAtoms["proton acceptor"],"Proton acceptor"]);
      for(const [i,label] of siteTags){
          if(i==null)continue;
        const tag=document.createElement("span");tag.className="centerBadge transferBadge";tag.textContent=label;
        container.appendChild(tag);transferTags.push([i,tag]);
    }
      if(row.cameraAtoms.base!==undefined)atoms[row.cameraAtoms.target].scale.setScalar(.25);
    const render=()=>{
      renderer.render(scene,camera);
      projectTags(atoms,camera,tags,container.clientWidth,container.clientHeight);
      refresh.current?.();
      for(const [i,tag] of transferTags){
        const pos=atoms[i].position.clone().project(camera);
        tag.hidden=!atoms[i].visible || Math.abs(pos.z)>1;
        const acceptor=row.cameraAtoms["proton acceptor"], donor=row.cameraAtoms.nucleophile;
        if(acceptor!=null && (i===acceptor || i===donor)){
          // Place both tags outside the proton's path, including after orbiting.
          const other=atoms[i===acceptor?donor:acceptor].position.clone().project(camera);
          tag.style.transform=pos.x<other.x?"translate(calc(-100% - 18px),8px)":"translate(18px,8px)";
          tag.style.maxWidth="128px";
        }
        tag.style.left=((pos.x+1)*50)+"%";tag.style.top=((1-pos.y)*50)+"%";
      }
      for(const [i,tag] of chargeTags){
        const atom=atoms[i];
        const pos=atom.position.clone().applyMatrix4(camera.matrixWorldInverse);
        pos.y+=atom.scale.y;
        pos.applyMatrix4(camera.projectionMatrix);
        tag.hidden=!tag.textContent || !atom.visible || Math.abs(pos.z)>1;
        tag.style.left=((pos.x+1)*50)+"%";
        tag.style.top=((1-pos.y)*50)+"%";
      }
      const atom=atoms[Number(badge.dataset.atom)];
      if(!atom)return;
      const pos=atom.position.clone().project(camera);
      badge.hidden=!atom.visible || Math.abs(pos.z)>1;
      badge.style.left=((pos.x+1)*50)+"%";
      badge.style.top=((1-pos.y)*50)+"%";
    };
    controls.addEventListener("change",render);
    let distance=1;
    function fitViewport(){
      const {width,height}=container.getBoundingClientRect();
      if(!width||!height)return;
      camera.aspect=width/height; camera.updateProjectionMatrix();
      const next=fitMolecule(camera,home,endpoints);
      controls.position0.copy(home).addScaledVector(direction,next);
      controls.target0.copy(home);
      if(controls.enabled)camera.position.sub(controls.target).multiplyScalar(next/distance).add(controls.target);
      distance=next;controls.maxDistance=distance*8;
      renderer.setSize(width,height,false); render();
    }
    fitViewport();
    const resize=new ResizeObserver(fitViewport);
    resize.observe(container);
    state.current={camera,controls,kit,sticks,atoms,halos,lines,incident,tube,solid,forming,markers,ghost,clash,badge,render,updateCharges,transferTags,previousEye:-1};
    return ()=>{
      badge.remove();
      for(const tag of chargeTags.values())tag.remove();
      ghost.geometry.dispose();ghost.material.dispose();clash.material.dispose();selectionMaterial.dispose();
      for(const [,tag] of transferTags)tag.remove();
      for(const group of markers.values())for(const arrow of group.children)arrow.dispose();
      resize.disconnect(); controls.dispose(); kit.dispose(); halo.dispose();
      tube.dispose();solid.dispose();forming.dispose();
      for(const tag of tags)tag.remove();
      for(const line of lines){line.geometry.dispose();line.material.dispose();}
      renderer.domElement.removeEventListener("webglcontextlost",lost);
      renderer.dispose?.();renderer.domElement.remove();state.current=null;
    };
  },[row,software,inline]);
  useEffect(()=>{if(inline)state.current?.controls.reset();},[inline,resetKey]);
  useEffect(()=>{
    const s=state.current;
    if(!s)return;
    const [labels,coords,bonds,partial,near]=row.frames[t];
    const acceptor=row.cameraAtoms["proton acceptor"];
    if(acceptor!=null){
      const complete=bonds.some(pair=>pair.includes(acceptor)&&pair.includes(row.cameraAtoms["transferred proton"]));
      for(const [i,tag] of s.transferTags){
        if(i===acceptor)tag.textContent=complete?row.afterProtonLoss.acid:"Proton acceptor · "+row.afterProtonLoss.acceptor;
        if(i===row.cameraAtoms.nucleophile)tag.textContent=complete?"Product":labels[i].endsWith("+")||t>=79?"Intermediate":"Nucleophile";
      }
    }
    coords.forEach((p,i)=>{
      s.atoms[i].position.fromArray(p); s.halos[i].position.fromArray(p);
      s.atoms[i].visible=i!==eye; s.halos[i].visible=clouds&&i!==eye;
      s.atoms[i].children[0].visible=!!highlighted?.includes(i) || (i===row.cameraAtoms["transferred proton"] && t>=70);
      if(i===row.cameraAtoms["transferred proton"])s.atoms[i].scale.setScalar(.23);
    });
    const point=row.teachingPoints?.find(p=>p.frame===t);
    for(const [frame,group] of s.markers)group.visible=frame===t;
    s.updateCharges(signs);
    if(point && !signs[point.center]){
      s.badge.dataset.atom=point.center; s.badge.textContent=point.label;
    }else{
      delete s.badge.dataset.atom; s.badge.hidden=true;
    }
    s.incident.clear();
    let used=0;
    function stick(a,b,p,q,weight=1,shift=0){
      const mesh=s.sticks[used]??=s.kit.mesh(s.kit.stick,0x60768c);
      used++;
      mesh.userData.bond=[a,b];
      placeStick(mesh,p,q,weight,shift);
    }
    for(const [a,b] of bonds){
      if(a===eye || b===eye)continue;
      const order=row.multipleBonds?.find(([i,j])=>(a===i&&b===j)||(a===j&&b===i))?.[2];
      const count=order===3?3:order===2?2:1;
      for(let k=0;k<count;k++)stick(a,b,s.atoms[a].position,s.atoms[b].position,1,.13*(k-(count-1)/2));
    }
    for(const [i,[p,q]] of aromaticSegments(coords,row.aromaticStrokes).entries()){
      const [a,b]=row.aromaticStrokes[i];
      if(a!==eye&&b!==eye)stick(a,b,vector(p),vector(q),.8);
    }
    for(const [a,b,order] of row.frames[t][6]??[]){
      if(a!==eye&&b!==eye)stick(a,b,s.atoms[a].position,s.atoms[b].position,order,.15);
    }
    for(let i=used;i<s.sticks.length;i++)s.sticks[i].visible=false;
    [bonds,partial,contacts?near:[]].forEach((edges,index)=>{
      const vertices=[], pairs=[];
      for(const [a,b] of edges){
        if((a===eye||b===eye) && index<2){
          const start=vector(coords[eye]);
          const axis=vector(coords[a===eye?b:a]).sub(start);
          const length=axis.length();
          axis.normalize();
          const step=index===0?length:.19;
          for(let d=.40;d<length;d+=step){
            const span=Math.min(length-d,index===0?length:.11);
            const mesh=new THREE.Mesh(s.tube,index===0?s.solid:s.forming);
            mesh.userData.bond=[a,b];
            mesh.scale.y=span;
            mesh.position.copy(start).addScaledVector(axis,d+span/2);
            mesh.quaternion.setFromUnitVectors(new THREE.Vector3(0,1,0),axis);
            s.incident.add(mesh);
          }
          continue;
        }
        if(index===0)continue;
        vertices.push(...coords[a],...coords[b]);
        pairs.push([a,b]);
      }
      if(index===0)return;
      const line=s.lines[index-1];
      line.userData.pairs=pairs;
      line.geometry.dispose();
      line.geometry=new THREE.BufferGeometry();
      line.geometry.setAttribute("position",new THREE.Float32BufferAttribute(vertices,3));
      line.computeLineDistances();
    });
    s.controls.enabled=eye<0;
    if(eye>=0){
      s.camera.position.fromArray(coords[eye]); s.camera.up.copy(up);
      if(heading.current) s.camera.rotation.copy(heading.current);
      else s.camera.lookAt(vector(coords[aim]));
    }else if(s.previousEye>=0){
      s.camera.up.set(0,1,0); s.controls.reset();
    }
    s.previousEye=eye;
    setDragMode(s.controls,pan,zoom);
    s.camera.zoom=zoom; s.camera.updateProjectionMatrix(); s.render();
  },[row,t,signs,eye,aim,zoom,pan,clouds,contacts,up,resetKey,software,highlighted]);
  useEffect(()=>{
    const s=state.current;
    if(!s || !trial)return;
    const path=trial.point.approaches[trial.index];
    s.ghost.visible=true;
    if(path.blocker!=null)s.clash.position.fromArray(row.frames[t][1][path.blocker]);
    const cancel=animateTrial(path,(position,amount)=>{
      s.ghost.position.fromArray(position);
      s.clash.visible=path.blocker!=null && amount>.01;
      s.clash.scale.setScalar(.88);s.clash.material.opacity=.35*amount;
      s.render();
    });
    return ()=>{cancel();s.ghost.visible=s.clash.visible=false;if(state.current===s)s.render();};
  },[row,t,trial,software]);
  function turn(dx,dy){
    const s=state.current;
    if(!s || eye<0)return;
    const angles=heading.current ?? new THREE.Euler().setFromQuaternion(s.camera.quaternion,"YXZ");
    angles.y-=dx;
    angles.x=THREE.MathUtils.clamp(angles.x-dy,-Math.PI/2,Math.PI/2);
    heading.current=angles;
    s.camera.rotation.copy(angles);
    s.render();
  }
  function clearHover(){
    cursor.current=null;
    setHitAtom(null);
    preview(null);
  }
  function inspectHover(e){
    const s=state.current;
    if(!s)return;
    const {ray,approach}=pickRay(e);
    preview(approach??null);
    if(approach!=null){setHitAtom(null);return;}
    const [hit]=ray.intersectObjects([...s.atoms,...s.sticks,...s.incident.children].filter(mesh=>mesh.visible),false);
    if(!hit){setHitAtom(null);return;}
    const rect=host.current.getBoundingClientRect();
    const index=hit.object.userData.bond?.[0]??s.atoms.indexOf(hit.object);
    setHitAtom({index,x:e.clientX-rect.left,y:e.clientY-rect.top});
  }
  useEffect(()=>{
    if(cursor.current)inspectHover(cursor.current);
  },[row,t,eye,zoom,resetKey]);
  function down(e){
    clearHover();
    if(!e.isPrimary){gesture.current=null;return;}
    if(pan || e.button!==0)return;
    gesture.current={id:e.pointerId,x:e.clientX,y:e.clientY,lastX:e.clientX,lastY:e.clientY,drag:false};
    if(eye>=0)e.target.setPointerCapture(e.pointerId);
  }
  function move(e){
    const g=gesture.current;
    if(!e.buttons && e.pointerType!=="touch"){
      cursor.current={clientX:e.clientX,clientY:e.clientY};
      inspectHover(cursor.current);
      return;
    }
    if(!g || g.id!==e.pointerId)return;
    if(Math.hypot(e.clientX-g.x,e.clientY-g.y)>4)g.drag=true;
    if(!g.drag)return;
    preview(null);
    turn((e.clientX-g.lastX)*.006,(e.clientY-g.lastY)*.006);
    g.lastX=e.clientX;g.lastY=e.clientY;
  }
  function pickRay(e){
    const s=state.current;
    if(!s)return;
    const rect=host.current.getBoundingClientRect();
    const pointer=new THREE.Vector2(2*(e.clientX-rect.left)/rect.width-1,1-2*(e.clientY-rect.top)/rect.height);
    const ray=new THREE.Raycaster();
    ray.setFromCamera(pointer,s.camera);
    ray.params.Line.threshold=.10/s.camera.zoom;
    const group=s.markers.get(t);
    if(group){
      const targets=group.children.flatMap(arrow=>arrow.children.filter(part=>part.userData.approach!=null));
      const [hit]=ray.intersectObjects(targets,false);
      if(hit)return {ray,approach:hit.object.userData.approach};
    }
    return {ray};
  }
  function upPointer(e){
    const g=gesture.current;
    gesture.current=null;
    const s=state.current;
    if(!s || !g || g.id!==e.pointerId || g.drag || Math.hypot(e.clientX-g.x,e.clientY-g.y)>4)return;
    const {ray,approach}=pickRay(e);
    if(approach!=null){onTrial(approach);return;}
    if(pinned!=null)onTrial(null);
    const [hit]=ray.intersectObjects(s.atoms.filter(atom=>atom.visible),false);
    if(hit){onPick(s.atoms.indexOf(hit.object));return;}
    const [bondHit]=ray.intersectObjects([s.lines[0],...s.sticks.filter(m=>m.visible),...s.incident.children],false);
    if(bondHit){
      const pair=bondHit.object.userData.bond??bondHit.object.userData.pairs[Math.floor(bondHit.index/2)];
      if(pair)onBond(pair);
    }
  }
  return <div className={inline?"cameraStage space":"cameraStage"}><div className="cameraCanvas" ref={host} tabIndex={0}
    onPointerDownCapture={down} onPointerMoveCapture={move} onPointerUpCapture={upPointer}
    onPointerLeave={clearHover} style={{cursor:hover!=null?"pointer":undefined}}
    onPointerCancel={()=>{gesture.current=null;clearHover()}}
    onKeyDown={e=>{
      if(inline && e.key==="Escape"){preview(null);onTrial(null);}
      if(inline && e.key.startsWith("Arrow")){
        e.preventDefault();
        const {camera,controls}=state.current;
        const orbit=new THREE.Spherical().setFromVector3(camera.position.clone().sub(controls.target));
        orbit.theta+=({ArrowLeft:-.12,ArrowRight:.12}[e.key]||0);
        orbit.phi+=({ArrowUp:-.12,ArrowDown:.12}[e.key]||0);
        camera.position.setFromSpherical(orbit.makeSafe()).add(controls.target);controls.update();return;
      }
      if(eye<0 || !["ArrowLeft","ArrowRight","ArrowUp","ArrowDown"].includes(e.key))return;
      e.preventDefault();
      turn(({ArrowLeft:-.12,ArrowRight:.12})[e.key]||0,({ArrowUp:-.12,ArrowDown:.12})[e.key]||0);
    }} aria-label="Perspective molecular view"/>{children}
    {point && [...(point.approaches??[]).map(p=>"Try approach: "+p.label),...(point.arrows??[]).map((_,i)=>"Explain productive approach "+(i+1))].map((label,i)=>
      <button key={i} className="approachKey" onFocus={()=>preview(i)} onBlur={()=>preview(null)} onClick={()=>onTrial(i)}>{label}</button>)}
    {compound && shown==null && <CanvasNote anchor={()=>hitAtom}>
      {compound.structure?<MoleculeName structure={compound.structure} fallback={compound.name} readOnly/>:compound.name}
    </CanvasNote>}
    <AttackNote point={point} index={shown} anchor={anchor} refresh={refresh}/>
    {eye>=0 && <LookStick key={eye} turn={turn}/>}</div>;
}

export default function AtomCamera({row,t,signs,clouds,contacts,onBond,onTrial,trial,pinned,initialEye=-1,highlighted,children}){
  const partner=row.cameraAtoms.base ?? row.cameraAtoms.nucleophile;
  const [eye,setEye]=useState(initialEye), [aim,setAim]=useState(initialEye===row.cameraAtoms.target?partner:row.cameraAtoms.target);
  const [resetKey,reset]=useState(0);
  const [zoom,setZoom]=useState(1);
  const atoms=row.frames[t][0];
  function label(i){
    const roles=Object.entries(row.cameraAtoms).filter(([,n])=>n===i).map(([role])=>role);
    return atoms[i]+" "+(i+1)+(roles.length?" · "+roles.join(", "):"");
  }
  function changeEye(i){
    if(i===aim)setAim(i===row.cameraAtoms.target?partner:row.cameraAtoms.target);
    if(i<0)setZoom(1);
    setEye(i);
  }
  return <><div className="cameraTools">
    <label>View from<select value={eye} onChange={e=>changeEye(+e.target.value)}><option value="-1">Orbit camera</option>{atoms.map((_,i)=><option key={i} value={i}>{label(i)}</option>)}</select></label>
    {eye>=0 && <label>Look toward<select value={aim} onChange={e=>setAim(+e.target.value)}>{atoms.map((_,i)=>i!==eye && <option key={i} value={i}>{label(i)}</option>)}</select></label>}
    <label>Zoom · {zoom.toFixed(1)}×<input type="range" min=".5" max="4" step=".1" value={zoom} onChange={e=>setZoom(+e.target.value)}/></label>
    {eye>=0 && <button onClick={()=>changeEye(-1)}>Exit atom POV</button>}
    {eye>=0 && <button onClick={()=>reset(n=>n+1)}>Face target</button>}
  </div><Scene {...{row,t,signs,eye,aim,zoom,clouds,contacts,resetKey,onBond,onTrial,trial,pinned,highlighted}} onPick={changeEye}>{children}</Scene>
  <small>{eye<0?"Click an atom to enter its POV. Drag to orbit. Right-drag to pan. Scroll or pinch to zoom.":"Hold the joystick to look around. Release it to stop. Click another atom to switch POV."}</small></>;
}
