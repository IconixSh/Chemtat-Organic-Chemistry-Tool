"use client";
import MolecularStage from "./molecular-stage";
import {ModelBoard,Tool} from "./studio";
import {useMemo, useState} from "react";
import dynamic from "next/dynamic";
import {aromaticCaption} from "./aromatic-bonds";
const BondInspector=dynamic(()=>import("./bond-inspector"),{ssr:false});


export default function BuilderModel({mol,anchor,select,attach,busy,flyIn=false,preview=false,horizontalTools=false}){
  const [zoom,setZoom]=useState(1);
  const [hydrogens,showHydrogens]=useState(true),[hover,highlight]=useState(null);
  const [inspection,inspect]=useState(null);
  const [resetKey,resetView]=useState(0);
  const [orbitalZoom,setOrbitalZoom]=useState(1);
  const orbitalView=Boolean(mol.geometry && inspection?.geometry===mol.geometry);
  const orbitalGeometry=useMemo(()=>{
    const g=mol.geometry;
    if(!g)return null;
    if(hydrogens)return {...g,showSymbols:true};
    const indices=g.bonds.flatMap(([a,b],i)=>g.symbols[a]==="H" || g.symbols[b]==="H"?[]:[i]);
    return {...g,showSymbols:true,bonds:indices.map(i=>g.bonds[i]),conjugatedBonds:indices.flatMap((i,j)=>g.conjugatedBonds?.includes(i)?[j]:[])};
  },[mol.geometry,hydrogens]);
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
  const {symbols,bonds}=mol.geometry;
  if(preview)return <MolecularStage geometry={mol.geometry} className="libraryModel" anchor={anchor} select={busy?undefined:select}
    label={select?"Select an attachment atom on the incoming molecule":"3D structure preview"}/>;
  const site=e=>{
    const id=e.target.closest("[data-site]")?.dataset.site;
    return id===undefined?null:Number(id);
  };
  function showBond(index){
    setOrbitalZoom(1);
    inspect({geometry:mol.geometry,index});
  }
  const tools=<>
    <Tool name="hydrogen" label="Hydrogens" active={hydrogens} onClick={()=>{
      showHydrogens(!hydrogens);
      if(orbitalView)showBond(-2);
    }}/>
    <Tool name="orbit" label="Bond orbital view" active={orbitalView} disabled={busy || !bonds.length}
      onClick={()=>orbitalView?inspect(null):showBond(-2)}/>
  </>;
  return <><ModelBoard allowPan={!orbitalView} zoom={orbitalView?orbitalZoom:zoom} setZoom={orbitalView?setOrbitalZoom:setZoom}
    onReset={()=>resetView(v=>v+1)} extraTools={tools} horizontalTools={horizontalTools}>
  {orbitalView?(orbitalGeometry.bonds.length?
    <BondInspector key={resetKey} geometry={orbitalGeometry} selection={inspection.index} onSelect={showBond} zoom={orbitalZoom}/>:
    <p className="noOrbitals">All bonds involve hydrogen. Turn on Hydrogens to see their orbitals.</p>):
  <MolecularStage geometry={mol.geometry} flyIn={flyIn} zoom={zoom} resetKey={resetKey} hydrogens={hydrogens}
    className="builderModel" anchor={hover??anchor} select={busy?undefined:select}
    label={attach?"Rotatable 3D molecule. Drop a fragment on an atom.":"Rotatable 3D molecule"}
    onDragOver={e=>{if(attach && !busy && e.dataTransfer.types.includes("application/x-molecular-fragment")){e.preventDefault();highlight(site(e));e.dataTransfer.dropEffect="copy"}}}
    onDragLeave={()=>highlight(null)}
    onDrop={e=>{e.preventDefault();highlight(null);const item=e.dataTransfer.getData("application/x-molecular-fragment");
      if(item&&attach&&!busy)attach(item,site(e)??anchor)}}/>}</ModelBoard>
    <p role="status">{orbitalView?"Turn off Bond orbital view to return to the molecule.":attach?<><b>Attachment site</b> {symbols[anchor]} {anchor+1}. Click another atom to move it.</>:"Drag the model to rotate it."}</p>
    {!orbitalView && mol.geometry.aromaticStrokes?.length>0 && <small>{aromaticCaption}</small>}</>;
}
