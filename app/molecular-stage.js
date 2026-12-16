"use client";
import {useEffect,useRef} from "react";
import * as THREE from "three";
import {OrbitControls} from "three/addons/controls/OrbitControls.js";
import {SVGRenderer} from "three/addons/renderers/SVGRenderer.js";
import {useContext} from "react";
import {PanMode} from "./studio";
import {setDragMode,molecularKit,initialView,fitMolecule,placeStick,atomTags,projectTags} from "./molecular-engine";
import {aromaticSegments} from "./aromatic-bonds";

// Mount once per structure. Selection, alignment and torsion update the existing
// meshes so the camera stays where the student put it.
export default function MolecularStage({geometry,comparison,positions,flyIn=false,overlap=0,zoom=1,resetKey,
  hydrogens=true,anchor,select,className,label,...events}){
  const pan=useContext(PanMode);
  const host=useRef(null),stage=useRef(null),pick=useRef(select);
  pick.current=select;
  const editable=!!select;
  useEffect(()=>{
    const node=host.current;
    let renderer;
    try{renderer=new THREE.WebGLRenderer({antialias:true,alpha:true});}
    catch{renderer=new SVGRenderer();}
    renderer.setPixelRatio(Math.min(devicePixelRatio,2));
    node.prepend(renderer.domElement);
    const scene=new THREE.Scene(),camera=comparison?new THREE.OrthographicCamera(-1,1,1,-1,.05,500):new THREE.PerspectiveCamera(42,1,.05,500);
    const controls=new OrbitControls(camera,node);
    controls.enableZoom=!node.closest(".modelBoard");
    const kit=molecularKit(scene,{software:renderer.isSVGRenderer || renderer.domElement.tagName==="svg"});
    const groups=[geometry,comparison].filter(Boolean).map((g,side)=>{
      const atoms=g.symbols.map(kit.atom),tags=atomTags(node,g.symbols);
      const color=comparison?(side?0xb24c28:0x226e77):0x60768c;
      const shellMaterial=new THREE.MeshBasicMaterial({color:comparison?color:0x008d79,side:THREE.BackSide});
      const difference=comparison?new THREE.MeshBasicMaterial({color:0xe99509,side:THREE.BackSide}):null;
      const shells=atoms.map((atom,i)=>{
        const marked=comparison && g.sites?.[i]!=null;
        const shell=new THREE.Mesh(kit.ball,marked?difference:shellMaterial);
        shell.scale.setScalar(marked?1.35:comparison?1.13:1.33);atom.add(shell);return shell;
      });
      const links=g.bonds.flatMap(([a,b,n])=>{
        const count=n===3?3:n===2?2:1;
        return Array.from({length:count},(_,i)=>({a,b,shift:.13*(i-(count-1)/2),mesh:kit.mesh(kit.stick,color)}));
      });
      const aromatic=(g.aromaticStrokes??[]).map(()=>kit.mesh(kit.stick,color));
      const targets=tags.map((tag,i)=>{
        if(!editable || g.symbols[i]==="H")return null;
        const target=document.createElement("button");
        target.type="button";target.dataset.site=i;target.className="atomTarget";
        target.setAttribute("aria-label","Select "+g.symbols[i]+" "+(i+1)+" as attachment site");
        target.onclick=e=>{if(!e.detail)pick.current?.(i);};
        node.appendChild(target);return target;
      });
      return {g,atoms,tags,targets,links,aromatic,shells,shellMaterial,difference};
    });
    let start,dragged=false;
    function down(e){start=[e.clientX,e.clientY,e.target.dataset.site];dragged=params.pan || e.button!==0;}
    function up(e){
      if(start && !dragged && start[2]!=null && Math.hypot(e.clientX-start[0],e.clientY-start[1])<5)pick.current?.(+start[2]);
      start=null;
    }
    function move(e){if(start && e.buttons && Math.hypot(e.clientX-start[0],e.clientY-start[1])>4)dragged=true;}
    node.addEventListener("pointerdown",down);
    node.addEventListener("pointerup",up);
    node.addEventListener("pointermove",move);
    const allAtoms=groups.flatMap(group=>group.atoms);
    const allTags=groups.flatMap(group=>group.tags);
    const points=groups.flatMap(({g})=>g.positions.map(p=>new THREE.Vector3(...p)));
    const center=comparison?new THREE.Vector3():new THREE.Box3().setFromPoints(points).getCenter(new THREE.Vector3());
    const radius=Math.max(1,...points.map(p=>p.distanceTo(center)));
    const view=comparison?new THREE.Vector3(0,0,1):initialView({start:geometry.positions,end:geometry.positions});
    let params={},distance=1;
    const entering=flyIn && !window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    let flight,remaining=entering?1:0;
    function draw(){
      if(entering){
        // Move the perspective frustum so the real meshes and projected labels arrive together.
        const w=node.clientWidth,h=node.clientHeight;
        camera.zoom=(params.zoom??1)*(1-.78*remaining);
        if(remaining && w && h)camera.setViewOffset(w,h,-.54*w*remaining,.3*h*remaining,w,h);
        else camera.clearViewOffset();
      }
      const right=new THREE.Vector3(1,0,0).applyQuaternion(camera.quaternion);
      groups.forEach(({g,atoms,links,aromatic,shells},side)=>{
        const coords=side?params.positions??g.positions:g.positions;
        const shift=comparison?(side?1:-1)*(radius+.45)*(1-(params.overlap??0)/100):0;
        atoms.forEach((atom,i)=>{
          atom.position.fromArray(coords[i]).addScaledVector(right,shift);
          atom.visible=params.hydrogens!==false || g.symbols[i]!=="H";
          shells[i].visible=!!comparison || params.anchor===i;
        });
        for(const {a,b,shift,mesh} of links){
          placeStick(mesh,atoms[a].position,atoms[b].position,1,shift);
          mesh.visible=atoms[a].visible && atoms[b].visible;
        }
        aromaticSegments(coords,g.aromaticStrokes).forEach(([a,b],i)=>
          placeStick(aromatic[i],new THREE.Vector3(...a).addScaledVector(right,shift),new THREE.Vector3(...b).addScaledVector(right,shift),.8));
      });
      renderer.render(scene,camera);
      // Overlay mode needs a single depth test across both structures.
      const projected=projectTags(allAtoms,camera,allTags,node.clientWidth,node.clientHeight);
      if(editable){
        groups[0].targets.forEach((button,i)=>{
          if(!button)return;
          const p=projected[i];
          button.hidden=!p || Math.abs(p.z)>1;
          if(button.hidden)return;
          button.setAttribute("aria-pressed",params.anchor===i);
          Object.assign(button.style,{left:p.x+"px",top:p.y+"px",width:Math.max(20,p.r*1.6)+"px",
            height:Math.max(20,p.r*1.6)+"px",zIndex:String(1+projected.filter(q=>q && q.z>p.z).length)});
        });
      }
    }
    function reset(){
      controls.target.copy(center);
      camera.position.copy(center).addScaledVector(view,distance);
      controls.update();
    }
    function resize(){
      const w=node.clientWidth,h=node.clientHeight;
      if(!w || !h)return;
      renderer.setSize(w,h);camera.aspect=w/h;
      if(comparison){
        const half=Math.max(radius+.65,(2*radius+1.15)/camera.aspect);
        camera.top=half;camera.bottom=-half;
        camera.left=-half*camera.aspect;camera.right=half*camera.aspect;
      }
      camera.updateProjectionMatrix();
      const old=distance;
      distance=comparison?(radius+.55)*Math.max(3.25,6/camera.aspect):fitMolecule(camera,center,points);
      camera.position.sub(controls.target).multiplyScalar(distance/old).add(controls.target);
      controls.update();draw();
    }
    reset();resize();
    const observer=new ResizeObserver(resize);observer.observe(node);
    controls.addEventListener("change",draw);
    function land(){
      if(!remaining)return;
      cancelAnimationFrame(flight);
      remaining=0;draw();
    }
    if(entering){
      const start=performance.now();
      const animate=now=>{
        remaining=Math.pow(1-Math.min(1,Math.max(0,now-start)/780),3);
        draw();
        if(remaining)flight=requestAnimationFrame(animate);
      };
      flight=requestAnimationFrame(animate);
      controls.addEventListener("start",land);
    }
    stage.current=next=>{
      if(params.zoom!==undefined && (params.zoom!==next.zoom || params.resetKey!==next.resetKey))land();
      if(params.resetKey!==next.resetKey)reset();
      setDragMode(controls,next.pan,next.zoom);
      params=next;camera.zoom=next.zoom;camera.updateProjectionMatrix();draw();
    };
    return ()=>{
      cancelAnimationFrame(flight);controls.removeEventListener("start",land);
      stage.current=null;observer.disconnect();controls.dispose();
      node.removeEventListener("pointerdown",down);node.removeEventListener("pointermove",move);node.removeEventListener("pointerup",up);
      for(const group of groups){
        group.shellMaterial.dispose();group.difference?.dispose();
        for(const el of [...group.tags,...group.targets])el?.remove();
      }
      kit.dispose();renderer.dispose?.();renderer.forceContextLoss?.();renderer.domElement.remove();
    };
  },[geometry,comparison,editable,flyIn]);
  useEffect(()=>stage.current?.({pan,zoom,positions,overlap,hydrogens,anchor,resetKey}),
    [geometry,comparison,editable,flyIn,pan,zoom,positions,overlap,hydrogens,anchor,resetKey]);
  return <div ref={host} className={"molecularStage "+className} aria-label={label} role={editable?"group":"img"} {...events}/>;
}
