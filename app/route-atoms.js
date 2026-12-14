"use client";
import {elementColor} from "./element-colors";
import {useEffect,useMemo,useRef,useState} from "react";
import {MoleculeName} from "./molecule-name";
import * as THREE from "three";
import {OrbitControls} from "three/addons/controls/OrbitControls.js";

// Pick a single view for both endpoints. Avoid hiding the reaction site behind
// another molecule while keeping the camera still during the animation.
function initialView(model){
  const points=[model.start,model.end].map(frame=>frame.map((p,i)=>p && new THREE.Vector3(...p)));
  const axes=[new THREE.Vector3(.3,.18,1).normalize()];
  for(let j=0;j<16;j++){
    const y=(j+.5)/8-1,r=Math.sqrt(1-y*y);
    axes.push(new THREE.Vector3(r*Math.cos(j*2.4),y,r*Math.sin(j*2.4)));
  }
  let best=axes[0],minimum=Infinity;
  for(const axis of axes){
    const right=new THREE.Vector3().crossVectors(new THREE.Vector3(0,1,0),axis).normalize();
    const up=new THREE.Vector3().crossVectors(axis,right);
    let score=0;
    for(const frame of points){
      const projected=frame.map(p=>p && [p.dot(right),p.dot(up)]).filter(Boolean);
      for(let i=0;i<projected.length;i++){
        const [x,y]=projected[i];
        for(let j=0;j<i;j++){
          const dx=x-projected[j][0],dy=y-projected[j][1];
          score+=Math.max(0,1-dx*dx-dy*dy)**2;
        }
      }
    }
    if(score<minimum){minimum=score;best=axis;}
  }
  return best;
}

export default function RouteAtoms({model,fraction,children,selection,onSelect,command,halosVisible=true}){
  const host=useRef(null),update=useRef(null);
  const setHalos=useRef(null);
  const savedView=useRef(null),highlight=useRef(null);
  const [failed,fail]=useState(false);
  const [picked,pick]=useState(null),[hovered,hover]=useState(null);
  const valences=useMemo(()=>{
    const sums=phase=>{
      const result=model.symbols.map(()=>0);
      for(const [a,b,n] of model[phase]){result[a]+=n;result[b]+=n;}
      return result;
    };
    const before=sums("before"),after=sums("after");
    return model.symbols.map((s,i)=>({
      name:model.elements?.[s]?.name??s,
      usual:model.elements?.[s]?.valences.join(", ")||"variable",
      before:before[i],after:after[i]
    }));
  },[model]);
  function current(i,f){
    const v=valences[i];
    return f===0 || v.before===v.after?v.before:f===1?v.after:v.before+"→"+v.after;
  }
  useEffect(()=>{
    pick(null);hover(null);
    const container=host.current;
    let renderer;
    try{renderer=new THREE.WebGLRenderer({antialias:true,alpha:true});}
    catch{fail(true);return;}
    fail(false);
    renderer.setPixelRatio(Math.min(window.devicePixelRatio||1,2));
    renderer.setClearColor(0xffffff,0);
    container.appendChild(renderer.domElement);
    const scene=new THREE.Scene(),camera=new THREE.PerspectiveCamera(42,1,.05,500);
    const controls=new OrbitControls(camera,renderer.domElement);
    const endpoints=[...model.start,...model.end].filter(Boolean).map(p=>new THREE.Vector3(...p));
    const center=new THREE.Box3().setFromPoints(endpoints).getCenter(new THREE.Vector3());
    const defaultView=initialView(model);
    const view=savedView.current??defaultView;
    let fitDistance=1;
    controls.target.copy(center);
    camera.position.copy(center).add(view);
    controls.update();
    scene.add(new THREE.HemisphereLight(0xffffff,0x84938e,2));
    const light=new THREE.DirectionalLight(0xffffff,2);light.position.set(3,7,5);scene.add(light);
    const ball=new THREE.SphereGeometry(1,20,16),stick=new THREE.CylinderGeometry(1,1,1,10);
    function mesh(shape,color){
      const obj=new THREE.Mesh(shape,new THREE.MeshStandardMaterial({color}));scene.add(obj);return obj;
    }
    const atoms=model.symbols.map(s=>mesh(ball,elementColor(s)));
    const selectedMaterial=new THREE.MeshBasicMaterial({color:0x6749a9,side:THREE.BackSide});
    const selectedShells=atoms.map(()=>{const shell=new THREE.Mesh(ball,selectedMaterial);shell.visible=false;scene.add(shell);return shell;});
    highlight.current=ids=>{
      const selected=new Set(ids??[]);
      selectedShells.forEach((shell,i)=>{shell.visible=selected.has(i);});
      draw();
    };
    const reagentIds=new Set(model.reagentAtoms??[]);
    const tags=atoms.map((_,i)=>{
      const tag=document.createElement("span");
      tag.className="routeElementLabel";tag.textContent=model.symbols[i];tag.dataset.atom=i;
      if(model.symbols[i]==="H")tag.classList.add("hydrogen");
      container.appendChild(tag);
      return tag;
    });
    const contacts=(model.coordination??[]).map(contact=>{
      const geometry=new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(),new THREE.Vector3()]);
      const line=new THREE.Line(geometry,new THREE.LineDashedMaterial({color:0x367cc2,dashSize:.14,gapSize:.12,transparent:true}));
      scene.add(line);return {...contact,line};
    });
    const ray=new THREE.Raycaster();
    let down=null;
    function pointerDown(e){down=[e.clientX,e.clientY];}
    function hitAtom(e){
      const rect=renderer.domElement.getBoundingClientRect();
      ray.setFromCamera({x:2*(e.clientX-rect.left)/rect.width-1,y:1-2*(e.clientY-rect.top)/rect.height},camera);
      const hit=ray.intersectObjects(atoms).find(h=>h.object.scale.x>.04);
      return hit?atoms.indexOf(hit.object):null;
    }
    function pointerUp(e){
      if(e.pointerType!=="mouse" && down && Math.hypot(e.clientX-down[0],e.clientY-down[1])<=5)pick(hitAtom(e));
      down=null;
    }
    function pointerMove(e){hover(down || e.pointerType==="touch"?null:hitAtom(e));}
    function pointerLeave(){hover(null);}
    renderer.domElement.addEventListener("pointermove",pointerMove);
    renderer.domElement.addEventListener("pointerleave",pointerLeave);
    renderer.domElement.addEventListener("pointerdown",pointerDown);
    renderer.domElement.addEventListener("pointerup",pointerUp);
    const outlines=new THREE.MeshBasicMaterial({color:0x008d79,side:THREE.BackSide});
    const halos=(model.reagentAtoms??[]).map(i=>{
      const halo=new THREE.Mesh(ball,outlines);scene.add(halo);return [i,halo];
    });
    const bonds=new Map();
    for(const [phase,list] of [["before",model.before],["after",model.after]])for(const [a,b,order] of list){
      const key=[Math.min(a,b),Math.max(a,b)].join("-");
      if(!bonds.has(key))bonds.set(key,{a,b,before:0,after:0,sticks:[]});
      bonds.get(key)[phase]=order;
    }
    for(const bond of bonds.values()){
      for(let i=0;i<Math.ceil(Math.max(bond.before,bond.after));i++)bond.sticks.push(mesh(stick,0x60768c));
    }
    const activeSites=new Set();
    for(const bond of bonds.values()){
      if(bond.before!==bond.after){
        for(const index of [bond.a,bond.b])if(model.symbols[index]!=="H")activeSites.add(index);
      }
    }
    const siteMaterial=new THREE.MeshBasicMaterial({color:0xe09c15,side:THREE.BackSide});
    const sites=[...activeSites].filter(i=>!reagentIds.has(i)).map(i=>{
      const shell=new THREE.Mesh(ball,siteMaterial);scene.add(shell);return [i,shell];
    });
    const axis=new THREE.Vector3(0,1,0),direction=new THREE.Vector3(),offset=new THREE.Vector3();
    const draw=()=>{
      renderer.render(scene,camera);
      const w=container.clientWidth,h=container.clientHeight;
      const points=atoms.map(atom=>{
        if(atom.scale.x<.05)return null;
        const p=atom.position.clone().project(camera);
        const edge=atom.position.clone().addScaledVector(new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld,0),atom.scale.x*1.32).project(camera);
        return {x:(1+p.x)*w/2,y:(1-p.y)*h/2,r:Math.max(4,Math.abs(edge.x-p.x)*w/2),z:p.z};
      });
      const nearer=[];
      for(const [i,p] of points.map((p,i)=>[i,p]).sort((a,b)=>(a[1]?.z??2)-(b[1]?.z??2))){
        const tag=tags[i];tag.hidden=true;
        if(!p || Math.abs(p.z)>1)continue;
        const covered=nearer.some(n=>Math.hypot(p.x-n.x,p.y-n.y)<n.r);
        nearer.push(p);
        if(covered || p.x<0 || p.y<0 || p.x>w || p.y>h)continue;
        tag.hidden=false;tag.style.left=p.x+"px";tag.style.top=p.y+"px";
        tag.style.fontSize=Math.min(13,Math.max(8,p.r*1.2))+"px";
      }
    };
    update.current=f=>{
      atoms.forEach((atom,i)=>{
        const a=model.start[i],b=model.end[i];
        atom.position.fromArray(a??b??[0,0,0]);
        if(a&&b)atom.position.lerp(new THREE.Vector3(...b),f);
        atom.scale.setScalar((model.symbols[i]==="H"?.19:.34)*(a?(b?1:1-f):b?f:0));
      });
      selectedShells.forEach((shell,i)=>{
        shell.position.copy(atoms[i].position);shell.scale.copy(atoms[i].scale).multiplyScalar(1.65);
      });
      for(const {donor,metal,forming,line} of contacts){
        const arr=line.geometry.attributes.position;
        for(const [j,i] of [donor,metal].entries())arr.setXYZ(j,...atoms[i].position.toArray());
        arr.needsUpdate=true;line.computeLineDistances();line.frustumCulled=false;
        line.material.opacity=forming?f:.9;
      }
      for(const [i,halo] of halos){
        halo.position.copy(atoms[i].position);halo.scale.copy(atoms[i].scale).multiplyScalar(1.38);
      }
      for(const [i,shell] of sites){
        shell.position.copy(atoms[i].position);
        shell.scale.copy(atoms[i].scale).multiplyScalar(1.45+.15*Math.sin(Math.PI*f));
      }
      for(const {a,b,before,after,sticks} of bonds.values()){
        const p=atoms[a].position,q=atoms[b].position;
        direction.subVectors(q,p);const length=direction.length();direction.normalize();
        offset.set(Math.abs(direction.y)>.9?1:0,Math.abs(direction.y)>.9?0:1,0).cross(direction).normalize();
        sticks.forEach((s,i)=>{
          const old=THREE.MathUtils.clamp(before-i,0,1),next=THREE.MathUtils.clamp(after-i,0,1);
          const weight=old*(1-f)+next*f;s.visible=weight>.005;
          s.position.copy(p).lerp(q,.5).addScaledVector(offset,.13*(i-(sticks.length-1)/2));
          s.scale.set(.05*weight,length,.05*weight);s.quaternion.setFromUnitVectors(axis,direction);
          s.material.color.setHex(old===next?0x60768c:old<next?0x168568:0xb15a39);
        });
      }
      draw();
    };
    function resize(){
      const w=container.clientWidth,h=container.clientHeight;
      if(!w || !h)return;
      renderer.setSize(w,h);camera.aspect=w/h;camera.updateProjectionMatrix();
      // Fit both endpoints in the camera's frame. This keeps interpolated atoms
      // in view without zooming during playback, even with partners side by side.
      const relativeView=camera.position.clone().sub(controls.target).divideScalar(fitDistance);
      const inverse=camera.quaternion.clone().invert();
      const slope=Math.tan(THREE.MathUtils.degToRad(camera.fov/2))*.93;
      fitDistance=3;
      for(const point of endpoints){
        const {x,y,z}=point.clone().sub(center).applyQuaternion(inverse);
        const extent=Math.max((Math.abs(x)+.6)/camera.aspect,Math.abs(y)+.6);
        fitDistance=Math.max(fitDistance,z+.6+extent/slope);
      }
      camera.position.copy(controls.target).addScaledVector(relativeView,fitDistance);
      controls.update();draw();
    }
    setHalos.current=visible=>{
      for(const [,shell] of [...halos,...sites])shell.visible=visible;
      draw();
    };
    if(command)command.current=factor=>{
      if(factor){
        const delta=camera.position.clone().sub(controls.target);
        delta.setLength(THREE.MathUtils.clamp(delta.length()*factor,.5,fitDistance*6));
        camera.position.copy(controls.target).add(delta);
      }else{
        controls.target.copy(center);
        camera.position.copy(center).addScaledVector(defaultView,fitDistance);
        controls.update();resize();
      }
      controls.update();draw();
    };
    const observer=new ResizeObserver(resize);observer.observe(container);resize();
    controls.addEventListener("change",draw);
    return ()=>{
      if(command)command.current=null;
      setHalos.current=null;
      savedView.current=camera.position.clone().sub(controls.target).divideScalar(fitDistance);
      for(const tag of tags)tag.remove();
      for(const {line} of contacts)line.geometry.dispose();
      renderer.domElement.removeEventListener("pointermove",pointerMove);
      renderer.domElement.removeEventListener("pointerleave",pointerLeave);
      renderer.domElement.removeEventListener("pointerdown",pointerDown);
      renderer.domElement.removeEventListener("pointerup",pointerUp);
      highlight.current=null;update.current=null;observer.disconnect();controls.dispose();ball.dispose();stick.dispose();siteMaterial.dispose();
      scene.traverse(o=>o.material?.dispose());renderer.dispose();renderer.forceContextLoss();renderer.domElement.remove();
    };
  },[model,command]);
  useEffect(()=>setHalos.current?.(halosVisible),[model,halosVisible]);
  useEffect(()=>update.current?.(fraction),[model,fraction]);
  useEffect(()=>highlight.current?.(selection?.atoms),[model,selection]);
  const inspected=hovered??picked;
  const changing=fraction>0 && fraction<1?valences.flatMap((v,i)=>v.before!==v.after?[i]:[]):[];
  return <><div className="routeAtomScene" ref={host} aria-label="Three-dimensional atom model">{failed&&<p>3D graphics are unavailable. Choose the projection to inspect this step.</p>}</div>
    <div className="stageNotes">
    {children}
    <div className="routeSceneKey" aria-label="Compounds and atom labels">
      {[...(model.participants??[]),...(model.productStructure?[{structure:model.productStructure,atoms:model.productAtoms,target:true}]:[])].map((p,i)=>
        <button type="button" key={i} aria-pressed={selection?.atoms===p.atoms} onClick={e=>onSelect({
          term:e.currentTarget.textContent,atoms:p.atoms,changes:p.changes,endpoint:p.target?"end":undefined
        })}>{p.target?"Target · ":""}{p.label??<MoleculeName structure={p.structure} fallback={p.target?"Product structure":"Input "+(i+1)}/>}</button>)}
    </div>
    <small>Select a compound to highlight its atoms. Drag to rotate and scroll to zoom.</small>
    {!!selection?.changes?.length && <p>{selection.changes.join(" · ")}</p>}
    {!!model.coordination?.length && <small>Dashed blue bonds show ether oxygen coordination to Mg.</small>}
    {inspected!=null && valences[inspected] && <output>{valences[inspected].name} {inspected+1} · Valence {current(inspected,fraction)} · Usual {valences[inspected].usual}</output>}
    {changing.length>0 && <p className="changingValence"><b>Changing valence</b> · {changing.map(i=>model.symbols[i]+(i+1)+" "+valences[i].before+" → "+valences[i].after).join(" · ")}</p>}
    </div></>;
}
