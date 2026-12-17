"use client";
import {setDragMode,molecularKit,initialView,fitMolecule,placeStick,atomTags,projectTags,atomRadius} from "./molecular-engine";
import {useEffect,useMemo,useRef,useState} from "react";
import {MoleculeName} from "./molecule-name";
import {CanvasNote} from "./canvas-note";
import * as THREE from "three";
import {OrbitControls} from "three/addons/controls/OrbitControls.js";

// Mechanism frames carry explicit signs. Schematic stages only have
// endpoint formal charges, so switch them with the dominant bond state.
export function routeCharge(model,i,f){
  const frame=model.motion?.[Math.round(f*100)];
  if(frame){
    if(frame.partialCharges?.[i])return frame.partialCharges[i];
    const signs=frame.labels[i].slice(model.symbols[i].length);
    if(!signs)return "";
    return (signs.length>1?signs.length:"")+(signs[0]==="-"?"−":"+");
  }
  const q=(f<.5?model.chargesBefore:model.chargesAfter)?.[i];
  const radicals=(f<.5?model.radicalsBefore:model.radicalsAfter)?.[i]??0;
  return (q?(Math.abs(q)>1?Math.abs(q):"")+(q<0?"−":"+"):"")+"•".repeat(radicals);
}

export function transferFrame(model,f){
  if(!model.path?.length)return null;
  const time=f*(model.path.length-1);
  const index=Math.min(model.path.length-2,Math.floor(time));
  return model.path[index].map((a,i)=>a.map((v,k)=>v+(model.path[index+1][i][k]-v)*(time-index)));
}

export function stageCompounds(model){
  const inputs=new Map();
  for(const p of model.participants??[]){
    const key=p.structure||p.label;
    if(!key || !p.atoms?.length)continue;
    const previous=inputs.get(key);
    if(!previous)inputs.set(key,{...p,label:p.label?.split(" · ")[0]});
    else inputs.set(key,{...previous,atoms:[...previous.atoms,...p.atoms]});
  }
  const compounds=[...inputs.values()];
  if(model.productStructure && model.productAtoms?.length)
    compounds.push({structure:model.productStructure,label:model.productLabel,atoms:model.productAtoms,target:true});
  return compounds;
}

function CompoundName({compound,readOnly=false}){
  const fallback=compound.label||compound.terms?.[0]||(compound.target?"Product":"Reactant");
  return compound.structure?<MoleculeName structure={compound.structure} fallback={fallback} readOnly={readOnly}/>:fallback;
}

export function MoleculeStrip({compounds,selected,highlight}){
  return <div className="moleculeStrip" role="group" aria-label="Molecules in this stage">
    {compounds.map((p,i)=><button type="button" key={i} aria-pressed={selected?.atoms===p.atoms}
      onClick={e=>highlight({term:e.currentTarget.textContent,atoms:p.atoms,changes:p.changes,endpoint:p.target?"end":"start"})}>
      <CompoundName compound={p}/>
    </button>)}
  </div>;
}

export default function RouteAtoms({pan,model,compounds,fraction,children,selection,command,onUnavailable,halosVisible=true}){
  const host=useRef(null),update=useRef(null);
  const orbit=useRef(null);
  const setHalos=useRef(null);
  const savedView=useRef(null),highlight=useRef(null);
  const [picked,pick]=useState(null),[hovered,hover]=useState(null);
  const projected=useRef([]),refreshNote=useRef(null);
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
    catch{onUnavailable(true);return;}
    renderer.setPixelRatio(Math.min(window.devicePixelRatio||1,2));
    renderer.setClearColor(0xffffff,0);
    container.appendChild(renderer.domElement);
    const scene=new THREE.Scene(),camera=new THREE.PerspectiveCamera(42,1,.05,500);
    const controls=new OrbitControls(camera,renderer.domElement);
    orbit.current=controls;
    const endpoints=[...model.start,...model.end,...(model.path??[]).flat()].filter(Boolean).map(p=>new THREE.Vector3(...p));
    const center=new THREE.Box3().setFromPoints(endpoints).getCenter(new THREE.Vector3());
    const defaultView=initialView(model);
    const view=savedView.current??defaultView;
    let fitDistance=1;
    controls.target.copy(center);
    camera.position.copy(center).add(view);
    controls.update();
    const {ball,stick,mesh,atom}=molecularKit(scene);
    const atoms=model.symbols.map(atom);
    const selectedMaterial=new THREE.MeshBasicMaterial({color:0x6749a9,side:THREE.BackSide});
    const selectedShells=atoms.map(()=>{const shell=new THREE.Mesh(ball,selectedMaterial);shell.visible=false;scene.add(shell);return shell;});
    highlight.current=ids=>{
      const selected=new Set(ids??[]);
      selectedShells.forEach((shell,i)=>{shell.visible=selected.has(i);});
      draw();
    };
    const reagentIds=new Set(model.reagentAtoms??[]);
    const tags=atomTags(container,model.symbols);
    const contacts=(model.coordination??[]).map(contact=>{
      const geometry=new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(),new THREE.Vector3()]);
      const line=new THREE.Line(geometry,new THREE.LineDashedMaterial({color:0x367cc2,dashSize:.14,gapSize:.12,transparent:true}));
      scene.add(line);return {...contact,line};
    });
    const ray=new THREE.Raycaster();
    let down=null,pointer=null;
    function pointerDown(e){down=[e.clientX,e.clientY];pointer=null;hover(null);pick(null);}
    function hitAtom(e){
      const rect=renderer.domElement.getBoundingClientRect();
      ray.setFromCamera({x:2*(e.clientX-rect.left)/rect.width-1,y:1-2*(e.clientY-rect.top)/rect.height},camera);
      const hit=ray.intersectObjects(pickable).find(h=>h.object.scale.x>.004);
      if(!hit)return null;
      const {a,b}=hit.object.userData;
      if(b===undefined)return a;
      return hit.point.distanceToSquared(atoms[a].position)<hit.point.distanceToSquared(atoms[b].position)?a:b;
    }
    function pointerUp(e){
      if(down && Math.hypot(e.clientX-down[0],e.clientY-down[1])<=5)pick(hitAtom(e));
      down=null;
    }
    function pointerMove(e){
      pointer=down || e.pointerType==="touch"?null:{clientX:e.clientX,clientY:e.clientY};
      hover(pointer?hitAtom(pointer):null);
    }
    function pointerLeave(){pointer=null;hover(null);}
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
    const pickable=[...atoms];
    atoms.forEach((atom,a)=>{atom.userData={a};});
    for(const {a,b,sticks} of bonds.values()){
      for(const stick of sticks){stick.userData={a,b};pickable.push(stick);}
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
    const draw=()=>{
      renderer.render(scene,camera);
      if(pointer)hover(hitAtom(pointer));
      const w=container.clientWidth,h=container.clientHeight;
      projected.current=projectTags(atoms,camera,tags,w,h);
      tags.forEach((tag,i)=>{
        const p=projected.current[i];
        if(p && tag.dataset.charge)tag.style.setProperty("--charge-offset",Math.max(10,p.r*.8)+"px");
      });
      refreshNote.current?.();
    };
    update.current=f=>{
      const frame=model.motion?.[Math.round(f*100)];
      const positions=frame?.xyz??transferFrame(model,f);
      atoms.forEach((atom,i)=>{
        const sign=routeCharge(model,i,f);
        if(sign)tags[i].dataset.charge=sign;
        else delete tags[i].dataset.charge;
        if(positions){
          atom.position.fromArray(positions[i]);
          return;
        }
        const a=model.start[i],b=model.end[i];
        atom.position.fromArray(a??b??[0,0,0]);
        if(a&&b)atom.position.lerp(new THREE.Vector3(...b),f);
        atom.scale.setScalar(atomRadius(model.symbols[i])*(a?(b?1:1-f):b?f:0));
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
        sticks.forEach((s,i)=>{
          const old=THREE.MathUtils.clamp(before-i,0,1),next=THREE.MathUtils.clamp(after-i,0,1);
          const order=frame?.orders[[Math.min(a,b),Math.max(a,b)].join("-")];
          const weight=order==null?old*(1-f)+next*f:THREE.MathUtils.clamp(order-i,0,1);
          placeStick(s,p,q,weight,.13*(i-(sticks.length-1)/2));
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
      fitDistance=fitMolecule(camera,center,endpoints);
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
      orbit.current=null;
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
  },[model,command,onUnavailable]);
  useEffect(()=>{if(orbit.current)setDragMode(orbit.current,pan);},[model,command,onUnavailable,pan]);
  useEffect(()=>setHalos.current?.(halosVisible),[model,halosVisible]);
  useEffect(()=>update.current?.(fraction),[model,fraction]);
  useEffect(()=>highlight.current?.(selection?.atoms),[model,selection]);
  const inspected=hovered??picked;
  const source=compounds.find(p=>!p.target && p.atoms.includes(inspected));
  const product=compounds.find(p=>p.target && p.atoms.includes(inspected));
  const coproduct=model.coproducts?.find(p=>p.atoms.includes(inspected));
  const molecule=fraction===1?product??coproduct??source:source??product;
  const departed=fraction===1 && !product && model.annotations?.find(n=>n.kind==="leaving" && (n.atom===inspected || n.atoms?.includes(inspected)));
  const changed=fraction===1 && !product && source?.atoms.some(i=>model.productAtoms?.includes(i));
  return <><div className="routeAtomScene" ref={host} aria-label="Three-dimensional atom model">
    {inspected!=null && valences[inspected] && <CanvasNote anchor={()=>projected.current[inspected]} refresh={refreshNote}>
      {(molecule || departed) && <strong>{departed?departed.label:<>{changed && !coproduct?"From ":""}<CompoundName compound={molecule} readOnly/></>}</strong>}
      {valences[inspected].name} {inspected+1} · Valence {current(inspected,fraction)} · Usual {valences[inspected].usual}
    </CanvasNote>}
  </div>
    <div className="stageNotes">
    {children}
    <small>Select a compound to highlight its atoms. Drag to rotate and scroll to zoom.</small>
    {!!selection?.changes?.length && <p>{selection.changes.join(" · ")}</p>}
    {!!model.coordination?.length && <small>Dashed blue bonds show ether oxygen coordination to Mg.</small>}
    </div></>;
}
