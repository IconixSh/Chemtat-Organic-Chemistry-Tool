"use client";
import {useEffect,useRef,useState} from "react";
import * as THREE from "three";
import {OrbitControls} from "three/addons/controls/OrbitControls.js";

const colors={C:0x405164,H:0xcad4dc,O:0xcf4441,N:0x467fc7,Br:0x985037,Cl:0x50944b,I:0x8265ad,F:0x50944b,Mg:0x74ad7b};

export default function RouteAtoms({model,fraction}){
  const host=useRef(null),update=useRef(null);
  const savedView=useRef(null);
  const [failed,fail]=useState(false);
  const [picked,pick]=useState(null);
  useEffect(()=>{
    pick(null);
    const container=host.current;
    let renderer;
    try{renderer=new THREE.WebGLRenderer({antialias:true});}
    catch{fail(true);return;}
    renderer.setClearColor(0xf2f6f3);
    container.appendChild(renderer.domElement);
    const scene=new THREE.Scene(),camera=new THREE.PerspectiveCamera(42,1,.05,500);
    const controls=new OrbitControls(camera,renderer.domElement);
    const bounds=new THREE.Box3();
    for(const point of [...model.start,...model.end]) if(point)bounds.expandByPoint(new THREE.Vector3(...point));
    const sphere=bounds.getBoundingSphere(new THREE.Sphere());
    controls.target.copy(sphere.center);
    const radius=Math.max(2,sphere.radius);
    camera.position.copy(sphere.center).addScaledVector(savedView.current??new THREE.Vector3(.4,.2,1).normalize().multiplyScalar(3.8),radius);
    controls.update();
    scene.add(new THREE.HemisphereLight(0xffffff,0x84938e,2));
    const light=new THREE.DirectionalLight(0xffffff,2);light.position.set(3,7,5);scene.add(light);
    const ball=new THREE.SphereGeometry(1,20,16),stick=new THREE.CylinderGeometry(1,1,1,10);
    function mesh(shape,color){
      const obj=new THREE.Mesh(shape,new THREE.MeshStandardMaterial({color}));scene.add(obj);return obj;
    }
    const atoms=model.symbols.map(s=>mesh(ball,colors[s]??0xbb9879));
    const reagentIds=new Set(model.reagentAtoms??[]);
    const notes=model.annotations??[];
    const tags=notes.map(note=>{
      const tag=document.createElement("span");
      tag.className="routeAtomTag "+note.kind;
      tag.textContent=note.label;
      container.appendChild(tag);
      return [note.atom,tag];
    });
    const ray=new THREE.Raycaster();
    let down=null;
    function pointerDown(e){down=[e.clientX,e.clientY];}
    function pointerUp(e){
      if(!down || Math.hypot(e.clientX-down[0],e.clientY-down[1])>5)return;
      const rect=renderer.domElement.getBoundingClientRect();
      ray.setFromCamera({x:2*(e.clientX-rect.left)/rect.width-1,y:1-2*(e.clientY-rect.top)/rect.height},camera);
      const hit=ray.intersectObjects(atoms)[0];
      if(!hit){pick(null);return;}
      const i=atoms.indexOf(hit.object);
      pick({i,label:notes.find(n=>n.atom===i || n.atoms?.includes(i))?.label??
        (reagentIds.has(i)?"Reagent or partner atom":model.start[i]?"Input atom":"Atom introduced during the step")});
    }
    renderer.domElement.addEventListener("pointerdown",pointerDown);
    renderer.domElement.addEventListener("pointerup",pointerUp);
    const outlines=new THREE.MeshBasicMaterial({color:0x00a58e,side:THREE.BackSide});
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
      for(let i=0;i<Math.ceil(Math.max(bond.before,bond.after));i++)bond.sticks.push(mesh(stick,0x81918d));
    }
    const activeSites=new Set();
    for(const bond of bonds.values()){
      if(bond.before!==bond.after){
        for(const index of [bond.a,bond.b])if(model.symbols[index]!=="H")activeSites.add(index);
      }
    }
    const siteMaterial=new THREE.MeshBasicMaterial({color:0xf2ba58,transparent:true,opacity:.28,depthWrite:false});
    const sites=[...activeSites].filter(i=>!reagentIds.has(i)).map(i=>{
      const shell=new THREE.Mesh(ball,siteMaterial);scene.add(shell);return [i,shell];
    });
    const axis=new THREE.Vector3(0,1,0),direction=new THREE.Vector3(),offset=new THREE.Vector3();
    const draw=()=>{
      renderer.render(scene,camera);
      for(const [i,tag] of tags){
        const p=atoms[i].position.clone().project(camera);
        tag.hidden=atoms[i].scale.x<.05 || Math.abs(p.z)>1;
        tag.style.left=((p.x+1)*50)+"%";
        tag.style.top=((1-p.y)*50)+"%";
      }
    };
    update.current=f=>{
      atoms.forEach((atom,i)=>{
        const a=model.start[i],b=model.end[i];
        atom.position.fromArray(a??b??[0,0,0]);
        if(a&&b)atom.position.lerp(new THREE.Vector3(...b),f);
        atom.scale.setScalar((model.symbols[i]==="H"?.19:.34)*(a?(b?1:1-f):b?f:0));
      });
      for(const [i,halo] of halos){
        halo.position.copy(atoms[i].position);halo.scale.copy(atoms[i].scale).multiplyScalar(1.18);
      }
      for(const [i,shell] of sites){
        shell.position.copy(atoms[i].position);
        shell.scale.copy(atoms[i].scale).multiplyScalar(1.32+.2*Math.sin(Math.PI*f));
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
          s.material.color.setHex(old===next?0x81918d:old<next?0x168568:0xb15a39);
        });
      }
      draw();
    };
    function resize(){
      const w=Math.max(1,container.clientWidth),h=container.clientHeight||320;
      renderer.setSize(w,h);camera.aspect=w/h;camera.updateProjectionMatrix();draw();
    }
    const observer=new ResizeObserver(resize);observer.observe(container);resize();
    controls.addEventListener("change",draw);
    return ()=>{
      savedView.current=camera.position.clone().sub(controls.target).divideScalar(radius);
      for(const [,tag] of tags)tag.remove();
      renderer.domElement.removeEventListener("pointerdown",pointerDown);
      renderer.domElement.removeEventListener("pointerup",pointerUp);
      update.current=null;observer.disconnect();controls.dispose();ball.dispose();stick.dispose();siteMaterial.dispose();
      scene.traverse(o=>o.material?.dispose());renderer.dispose();renderer.forceContextLoss();renderer.domElement.remove();
    };
  },[model]);
  useEffect(()=>update.current?.(fraction),[model,fraction]);
  return <><div className="routeAtomScene" ref={host} aria-label="Three-dimensional atom model">{failed&&<p>3D graphics are unavailable. Choose the projection to inspect this step.</p>}</div>
    {picked && <output>{model.symbols[picked.i]} · Atom {picked.i+1} · {picked.label}</output>}</>;
}
