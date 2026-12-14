import {elementColor} from "./element-colors";
import { useEffect, useRef, useState, useMemo } from "react";
import LookStick from "./look-stick";
import {animateTrial} from "./approach-trial";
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

function Scene({row, t, eye, aim, zoom, clouds, contacts, onPick, onBond, onTrial, trial, resetKey, highlighted}) {
  const host = useRef(null), state = useRef(null);
  const gesture = useRef(null);
  const heading = useRef(null);
  useEffect(()=>{ heading.current=null; },[eye,aim,resetKey]);
  const [software,useSoftware] = useState(false);
  const up = useMemo(()=>referenceUp(row.frames,eye,aim),[row,eye,aim]);
  useEffect(()=>{
    const container=host.current;
    let renderer;
    if(!software){
      try { renderer=new THREE.WebGLRenderer({antialias:true}); }
      catch { useSoftware(true); return; }
    }else renderer=new SVGRenderer();
    const lost=e=>{e.preventDefault();useSoftware(true);};
    renderer.domElement.addEventListener("webglcontextlost",lost);
    renderer.setPixelRatio(Math.min(window.devicePixelRatio,2));
    container.appendChild(renderer.domElement);
    const scene=new THREE.Scene();
    scene.background=new THREE.Color(getComputedStyle(container).getPropertyValue("--model-bg").trim());
    const camera=new THREE.PerspectiveCamera(52,1,.025,1000);
    const controls=new OrbitControls(camera,renderer.domElement);
    const bounds=new THREE.Box3();
    for(const frame of row.frames) for(const point of frame[1]) bounds.expandByPoint(vector(point));
    const sphere=bounds.getBoundingSphere(new THREE.Sphere());
    const home=sphere.center;
    const distance=(sphere.radius+1.6)*2.8;
    camera.position.copy(home).addScaledVector(vector([.5,.25,1]).normalize(),distance);
    controls.target.copy(home);
    controls.minDistance=.3;
    controls.maxDistance=distance*8;
    controls.update();
    controls.saveState();
    scene.add(new THREE.HemisphereLight(0xffffff,0xbac7ca,2));
    const light=new THREE.DirectionalLight(0xffffff,2);
    light.position.set(4,8,6); scene.add(light);
    const geometry=new THREE.SphereGeometry(1,software?10:24,software?8:16);
    const materials=new Map();
    const halo=new THREE.MeshBasicMaterial({color:0x78b9d6,transparent:true,opacity:.12,depthWrite:false});
    const selectionMaterial=new THREE.MeshBasicMaterial({color:0x6749a9,side:THREE.BackSide});
    const atoms=[], halos=[];
    for(const [i,label] of row.frames[0][0].entries()){
      const symbol=label.replace(/[+-]/g,"");
      if(!materials.has(symbol)) materials.set(symbol,new THREE.MeshStandardMaterial({color:elementColor(symbol)}));
      const atom=new THREE.Mesh(geometry,materials.get(symbol));
      atom.scale.setScalar(symbol==="H"?.19:.31);
      const selection=new THREE.Mesh(geometry,selectionMaterial);
      selection.scale.setScalar(1.45);selection.visible=false;atom.add(selection);
      const cloud=new THREE.Mesh(geometry,halo);
      cloud.scale.setScalar(row.radii[i]);
      atoms.push(atom);halos.push(cloud);scene.add(atom,cloud);
    }
    function segments(color,dashed){
      const material=dashed ? new THREE.LineDashedMaterial({color,dashSize:.1,gapSize:.06}) : new THREE.LineBasicMaterial({color});
      const line=new THREE.LineSegments(new THREE.BufferGeometry(),material);
      scene.add(line);
      return line;
    }
    const lines=[segments(0x475961,false),segments(0xaa681a,true),segments(0xab312e,true),segments(0x527179,false),segments(0x475961,false)];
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
      for(const [from,to] of point.arrows??[]){
        const direction=vector(to).sub(vector(from));
        const length=direction.length();
        group.add(new THREE.ArrowHelper(direction.normalize(),vector(from),length,0x08796b,.32,.21));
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
      const siteTags=[[row.cameraAtoms["leaving group"],"Leaving group"],[row.cameraAtoms.nucleophile,"Nucleophile"]];
      if(row.cameraAtoms.base!==undefined)siteTags.push([row.cameraAtoms.target,"β-H"],[row.cameraAtoms.base,"Base"]);
      for(const [i,label] of siteTags){
          if(i==null)continue;
        const tag=document.createElement("span");tag.className="centerBadge transferBadge";tag.textContent=label;
        container.appendChild(tag);transferTags.push([i,tag]);
    }
      if(row.cameraAtoms.base!==undefined)atoms[row.cameraAtoms.target].scale.setScalar(.25);
    const render=()=>{
      renderer.render(scene,camera);
      for(const [i,tag] of transferTags){
        const pos=atoms[i].position.clone().project(camera);
        tag.hidden=!atoms[i].visible || Math.abs(pos.z)>1;
        tag.style.left=((pos.x+1)*50)+"%";tag.style.top=((1-pos.y)*50)+"%";
      }
      const atom=atoms[Number(badge.dataset.atom)];
      if(!atom)return;
      const pos=atom.position.clone().project(camera);
      badge.hidden=!atom.visible || Math.abs(pos.z)>1;
      badge.style.left=((pos.x+1)*50)+"%";
      badge.style.top=((1-pos.y)*50)+"%";
    };
    controls.addEventListener("change",render);
    function fitViewport(){
      const {width,height}=container.getBoundingClientRect();
      if(!width||!height)return;
      camera.aspect=width/height; camera.updateProjectionMatrix();
      renderer.setSize(width,height,false); render();
    }
    fitViewport();
    const resize=new ResizeObserver(fitViewport);
    resize.observe(container);
    state.current={camera,controls,atoms,halos,lines,incident,tube,solid,forming,markers,ghost,clash,badge,render,previousEye:-1};
    return ()=>{
      badge.remove();
      ghost.geometry.dispose();ghost.material.dispose();clash.material.dispose();selectionMaterial.dispose();
      for(const [,tag] of transferTags)tag.remove();
      for(const group of markers.values())for(const arrow of group.children)arrow.dispose();
      resize.disconnect(); controls.dispose(); geometry.dispose(); halo.dispose();
      tube.dispose();solid.dispose();forming.dispose();
      materials.forEach(m=>m.dispose());
      for(const line of lines){line.geometry.dispose();line.material.dispose();}
      renderer.domElement.removeEventListener("webglcontextlost",lost);
      renderer.dispose?.();renderer.domElement.remove();state.current=null;
    };
  },[row,software]);
  useEffect(()=>{
    const s=state.current;
    if(!s)return;
    const [,coords,bonds,partial,near]=row.frames[t];
    coords.forEach((p,i)=>{
      s.atoms[i].position.fromArray(p); s.halos[i].position.fromArray(p);
      s.atoms[i].visible=i!==eye; s.halos[i].visible=clouds&&i!==eye;
      s.atoms[i].children[0].visible=highlighted?.includes(i)??false;
    });
    const point=row.teachingPoints?.find(p=>p.frame===t);
    for(const [frame,group] of s.markers)group.visible=frame===t;
    if(point){
      s.badge.dataset.atom=point.center; s.badge.textContent=point.label;
    }else{
      delete s.badge.dataset.atom; s.badge.hidden=true;
    }
    s.incident.clear();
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
        vertices.push(...coords[a],...coords[b]);
        pairs.push([a,b]);
      }
      const line=s.lines[index];
      line.userData.pairs=pairs;
      line.geometry.dispose();
      line.geometry=new THREE.BufferGeometry();
      line.geometry.setAttribute("position",new THREE.Float32BufferAttribute(vertices,3));
      if(index)line.computeLineDistances();
    });
    const pi=s.lines[3], piVertices=[];
    pi.userData.pairs=row.frames[t][6]??[];
    for(const [a,b,order] of row.frames[t][6]??[]){
      const start=vector(coords[a]), end=vector(coords[b]);
      const axis=end.clone().sub(start).normalize();
      const offset=axis.clone().cross(Math.abs(axis.y)<.9?new THREE.Vector3(0,1,0):new THREE.Vector3(1,0,0)).normalize().multiplyScalar(.14);
      piVertices.push(...start.add(offset).toArray(),...end.add(offset).toArray());
      pi.material.transparent=true;pi.material.opacity=order;
    }
    pi.geometry.dispose();
    pi.geometry=new THREE.BufferGeometry();
    pi.geometry.setAttribute("position",new THREE.Float32BufferAttribute(piVertices,3));
    const aromatic=s.lines[4];
    aromatic.userData.pairs=row.aromaticStrokes??[];
    aromatic.geometry.dispose();
    aromatic.geometry=new THREE.BufferGeometry();
    aromatic.geometry.setAttribute("position",new THREE.Float32BufferAttribute(aromaticSegments(coords,row.aromaticStrokes).flat(2),3));
    s.controls.enabled=eye<0;
    if(eye>=0){
      s.camera.position.fromArray(coords[eye]); s.camera.up.copy(up);
      if(heading.current) s.camera.rotation.copy(heading.current);
      else s.camera.lookAt(vector(coords[aim]));
    }else if(s.previousEye>=0){
      s.camera.up.set(0,1,0); s.controls.reset();
    }
    s.previousEye=eye;
    s.camera.zoom=zoom; s.camera.updateProjectionMatrix(); s.render();
  },[row,t,eye,aim,zoom,clouds,contacts,up,resetKey,software,highlighted]);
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
  function down(e){
    if(!e.isPrimary){gesture.current=null;return;}
    if(e.button!==0)return;
    gesture.current={id:e.pointerId,x:e.clientX,y:e.clientY,lastX:e.clientX,lastY:e.clientY,drag:false};
    if(eye>=0)e.target.setPointerCapture(e.pointerId);
  }
  function move(e){
    const g=gesture.current;
    if(!g || g.id!==e.pointerId)return;
    if(Math.hypot(e.clientX-g.x,e.clientY-g.y)>4)g.drag=true;
    if(!g.drag)return;
    turn((e.clientX-g.lastX)*.006,(e.clientY-g.lastY)*.006);
    g.lastX=e.clientX;g.lastY=e.clientY;
  }
  function upPointer(e){
    const g=gesture.current;
    gesture.current=null;
    const s=state.current;
    if(!s || !g || g.id!==e.pointerId || g.drag || Math.hypot(e.clientX-g.x,e.clientY-g.y)>4)return;
    const rect=host.current.getBoundingClientRect();
    const pointer=new THREE.Vector2(2*(e.clientX-rect.left)/rect.width-1,1-2*(e.clientY-rect.top)/rect.height);
    const ray=new THREE.Raycaster();
    ray.setFromCamera(pointer,s.camera);
    ray.params.Line.threshold=.10/s.camera.zoom;
    const group=s.markers.get(t);
    if(group){
      const targets=group.children.flatMap(arrow=>arrow.children.filter(part=>part.userData.approach!=null));
      const [hit]=ray.intersectObjects(targets,false);
      if(hit){onTrial(hit.object.userData.approach);return;}
    }
    const [hit]=ray.intersectObjects(s.atoms.filter(atom=>atom.visible),false);
    if(hit){onPick(s.atoms.indexOf(hit.object));return;}
    const [bondHit]=ray.intersectObjects([s.lines[0],s.lines[1],s.lines[3],s.lines[4],...s.incident.children],false);
    if(bondHit){
      const pair=bondHit.object.userData.bond??bondHit.object.userData.pairs[Math.floor(bondHit.index/2)];
      if(pair)onBond(pair);
    }
  }
  return <div className="cameraStage"><div className="cameraCanvas" ref={host} tabIndex={0}
    onPointerDownCapture={down} onPointerMoveCapture={move} onPointerUpCapture={upPointer}
    onPointerCancel={()=>{gesture.current=null}}
    onKeyDown={e=>{
      if(eye<0 || !["ArrowLeft","ArrowRight","ArrowUp","ArrowDown"].includes(e.key))return;
      e.preventDefault();
      turn(({ArrowLeft:-.12,ArrowRight:.12})[e.key]||0,({ArrowUp:-.12,ArrowDown:.12})[e.key]||0);
    }} aria-label="Perspective molecular view"/>{eye>=0 && <LookStick key={eye} turn={turn}/>}</div>;
}

export default function AtomCamera({row,t,clouds,contacts,onBond,onTrial,trial,initialEye=-1,highlighted}){
  const partner=row.cameraAtoms.base ?? row.cameraAtoms.nucleophile;
  const [eye,setEye]=useState(initialEye), [aim,setAim]=useState(initialEye===row.cameraAtoms.target?partner:row.cameraAtoms.target);
  const [resetKey,reset]=useState(0);
  const [zoom,setZoom]=useState(1);
  const atoms=row.frames[0][0];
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
  </div><Scene {...{row,t,eye,aim,zoom,clouds,contacts,resetKey,onBond,onTrial,trial,highlighted}} onPick={changeEye}/>
  <small>{eye<0?"Click an atom to enter its POV. Drag to orbit. Right-drag to pan. Scroll or pinch to zoom.":"Hold the joystick to look around. Release it to stop. Click another atom to switch POV."}</small></>;
}
