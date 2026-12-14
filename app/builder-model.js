"use client";
import {elementColor} from "./element-colors";
import {ModelBoard} from "./studio";
import {useRef, useState} from "react";
import dynamic from "next/dynamic";
import {aromaticCaption, aromaticSegments} from "./aromatic-bonds";
const BondInspector=dynamic(()=>import("./bond-inspector"),{ssr:false});


export default function BuilderModel({mol,anchor,select,attach,busy,preview=false}){
  const [angles,rotate]=useState([.35,-.32]), [zoom,setZoom]=useState(1);
  const [hydrogens,showHydrogens]=useState(true),[hover,highlight]=useState(null);
  const gesture=useRef(null);
  const [inspection,inspect]=useState(null);
  const [inspectionTarget,setInspectionTarget]=useState(null);
  const pickingBond=Boolean(mol.geometry && inspectionTarget===mol.geometry && !busy && !preview);
  function openBond(index){
    if(!pickingBond)return;
    setInspectionTarget(null);
    inspect({geometry:mol.geometry,index});
  }
  if(!mol.geometry)return <><svg className={preview?"libraryModel":"builderModel"} viewBox="0 0 540 270" aria-label="Molecule bond-line structure"
    onDragOver={e=>{if(attach && !busy && e.dataTransfer.types.includes("application/x-molecular-fragment"))e.preventDefault();}}
    onDrop={e=>{const fragment=e.dataTransfer.getData("application/x-molecular-fragment");
      if(fragment && attach && !busy){e.preventDefault();attach(fragment,Number(e.target.closest("[data-site]")?.dataset.site??anchor));}}}>
    <image href={mol.image} width="540" height="270"/>
    {select && !busy && mol.atoms.map(({symbol,x,y},i)=><circle key={i} cx={x} cy={y} r="12" data-site={i}
      fill="transparent" stroke={anchor===i?"var(--accent)":"none"} strokeWidth="2" tabIndex={0} role="button"
      aria-label={"Select "+symbol+" "+(i+1)+" as attachment site"} aria-pressed={anchor===i} onClick={()=>select(i)}
      onKeyDown={e=>{if(e.key==="Enter" || e.key===" "){e.preventDefault();select(i);}}}/>)}</svg>
    <small>2D structure · 3D coordinates unavailable.</small></>;
  const {positions,symbols,bonds}=mol.geometry;
  const center=[0,1,2].map(k=>positions.reduce((sum,p)=>sum+p[k],0)/positions.length);
  const radius=Math.max(1,...positions.map(p=>Math.hypot(...p.map((v,k)=>v-center[k]))));
  const scale=124*zoom/radius;
  const [yaw,pitch]=angles;
  const project=p=>{
    const [x,y,z]=p.map((v,k)=>v-center[k]);
    const depth=z*Math.cos(yaw)-x*Math.sin(yaw);
    return [260+scale*(x*Math.cos(yaw)+z*Math.sin(yaw)),152-scale*(y*Math.cos(pitch)-depth*Math.sin(pitch)),depth*Math.cos(pitch)+y*Math.sin(pitch)];
  };
  const points=positions.map(project);
  const parts=[];
  const canSelect=Boolean(select) && !busy && !pickingBond;
  for(const [index,[a,b,order]] of bonds.entries()){
    if(!hydrogens && (symbols[a]==="H" || symbols[b]==="H"))continue;
    const [x,y,z]=points[a], [u,v,w]=points[b];
    const length=Math.hypot(u-x,v-y)||1;
    const offsets=order<=1.5?[0]:order===3?[-4,0,4]:[-2.4,2.4];
    const label="Inspect "+symbols[a]+(a+1)+" – "+symbols[b]+(b+1);
    parts.push({z:Math.min(z,w),node:<g key={"b"+a+"-"+b} data-bond={pickingBond?index:undefined} className={pickingBond?"pickBond":undefined}
      role={pickingBond?"button":undefined} aria-label={pickingBond?label:undefined} tabIndex={pickingBond?0:undefined}
      pointerEvents={pickingBond?"auto":"none"} onKeyDown={e=>{if(pickingBond && (e.key==="Enter" || e.key===" ")){e.preventDefault();openBond(index);}}}>
      {pickingBond && <><title>{label}</title><line x1={x} y1={y} x2={u} y2={v} stroke="var(--accent)" strokeOpacity=".25" strokeWidth={14} strokeLinecap="round"/></>}{offsets.map(o=>
      <line key={o} x1={x+o*(y-v)/length} y1={y+o*(u-x)/length}
        x2={u+o*(y-v)/length} y2={v+o*(u-x)/length} stroke={pickingBond?"var(--accent)":"#60768c"}
        strokeWidth={order<=1.5?3:2}/>)}</g>});
  }
  aromaticSegments(positions,mol.geometry.aromaticStrokes).forEach((segment,i)=>{
    const [a,b]=segment.map(project);
    parts.push({z:(a[2]+b[2])/2,node:<line key={"pi"+i} className="aromaticBond" x1={a[0]} y1={a[1]}
      x2={b[0]} y2={b[1]} stroke="#60768c" strokeWidth={2.5} pointerEvents="none"/>});
  });
  points.forEach(([x,y,z],i)=>{
    const h=symbols[i]==="H";
    if(h&&!hydrogens)return;
    const r=h?4.5:Math.min(15,Math.max(7,scale*.26));
    const interactive=canSelect && !h;
    parts.push({z,node:<g key={i} data-site={h?undefined:i} pointerEvents={h?"none":"auto"}
      role={interactive?"button":undefined} aria-label={interactive?"Select "+symbols[i]+" "+(i+1)+" as attachment site":undefined}
      aria-pressed={interactive?anchor===i:undefined} tabIndex={interactive?0:undefined}
      onClick={preview && interactive?()=>select(i):undefined}
      onKeyDown={e=>{if(interactive && (e.key==="Enter" || e.key===" ")){e.preventDefault();select(i);}}}>
      <title>{symbols[i]} {i+1}</title>
      {anchor===i && !h && <circle cx={x} cy={y} r={r+3.5} fill="none" stroke="var(--accent)" strokeWidth="3"/>}
      <circle cx={x} cy={y} r={r} fill={elementColor(symbols[i])} stroke={hover===i?"var(--accent)":anchor===i?"#14b8a6":"#ffffff"} strokeWidth={hover===i||anchor===i?3:1}/>
      {!h&&<text x={x} y={y+3.5} textAnchor="middle" fill="white" fontSize={Math.min(11,r+1)}>{symbols[i]}</text>}</g>});
  });
  const atomTargets=canSelect && points.map(([x,y,z],i)=>({x,y,z,i}))
    .filter(p=>symbols[p.i]!=="H").sort((a,b)=>a.z-b.z)
    .map(({x,y,i})=><circle key={i} cx={x} cy={y} r={Math.min(15,Math.max(7,scale*.26))}
      fill="transparent" data-site={i} aria-hidden="true" onClick={preview?()=>select(i):undefined}>
      <title>Select {symbols[i]} {i+1} as attachment site</title></circle>);
  if(preview)return <svg className="libraryModel" viewBox="0 0 520 306" role={canSelect?"group":"img"} aria-label={canSelect?"Select an attachment atom on the incoming molecule":"3D structure preview"}>
    {parts.sort((a,b)=>a.z-b.z).map(part=>part.node)}{atomTargets}</svg>;
  const site=e=>{
    const id=e.target.closest("[data-site]")?.dataset.site;
    return id===undefined?null:Number(id);
  };
  return <><ModelBoard zoom={zoom} setZoom={setZoom} onReset={()=>rotate([.35,-.32])}>
  <svg viewBox="0 0 520 306" className="builderModel" aria-label={attach?"Rotatable 3D molecule. Drop a fragment on an atom.":"Rotatable 3D molecule"}
    onPointerDown={e=>{if(e.button!==0||busy)return;gesture.current={x:e.clientX,y:e.clientY,site:site(e),bond:e.target.closest("[data-bond]")?.dataset.bond,drag:false};e.currentTarget.setPointerCapture(e.pointerId)}}
    onPointerMove={e=>{const g=gesture.current;if(!g)return;const dx=e.clientX-g.x,dy=e.clientY-g.y;
      if(!g.drag&&Math.hypot(dx,dy)<3)return;g.drag=true;rotate(([a,b])=>[a+dx/85,b+dy/85]);g.x=e.clientX;g.y=e.clientY}}
    onPointerUp={()=>{const g=gesture.current;if(g&&!g.drag&&!busy){if(canSelect && g.site!==null)select(g.site);else if(g.bond!==undefined)openBond(+g.bond);}gesture.current=null}}
    onLostPointerCapture={()=>{gesture.current=null}}
    onDragOver={e=>{if(attach && !busy && e.dataTransfer.types.includes("application/x-molecular-fragment")){e.preventDefault();highlight(site(e));e.dataTransfer.dropEffect="copy"}}}
    onDragLeave={()=>highlight(null)}
    onDrop={e=>{e.preventDefault();highlight(null);const item=e.dataTransfer.getData("application/x-molecular-fragment");
      if(item&&attach&&!busy)attach(item,site(e)??anchor)}}>
    {parts.sort((a,b)=>a.z-b.z).map(part=>part.node)}{atomTargets}
  </svg></ModelBoard><p role="status">{pickingBond?"Select a highlighted bond to inspect its orbitals.":attach?<>Attachment site: <b>{symbols[anchor]} {anchor+1}</b>. Click another atom to move it.</>:"Drag the model to rotate it."}</p>{mol.geometry.aromaticStrokes?.length>0 && <small>{aromaticCaption}</small>}<div className="modelTools"><label><input type="checkbox" checked={hydrogens} onChange={e=>showHydrogens(e.target.checked)}/> Hydrogens</label>
    <label>Zoom <input type="range" min=".5" max="3" step=".05" value={zoom} onChange={e=>setZoom(+e.target.value)}/></label>
    {bonds.length>0 && <button type="button" disabled={busy} aria-pressed={pickingBond} onClick={()=>setInspectionTarget(pickingBond?null:mol.geometry)}>{pickingBond?"Cancel bond inspection":"Inspect bond orbitals"}</button>}</div>
    {inspection?.geometry===mol.geometry && <BondInspector geometry={mol.geometry} initialBond={inspection.index} onClose={()=>inspect(null)}/>}</>;
}
