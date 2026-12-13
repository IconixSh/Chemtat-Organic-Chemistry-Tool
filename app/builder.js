"use client";
import {useEffect, useRef, useState} from "react";

import BuilderModel from "./builder-model";
import Resonance from "./resonance";
import ChemicalLibrary from "./chemical-library";
import ResultHeader from "./result-header";

const elements=["C","N","O","S","P","F","Cl","Br","I"];
const groups=["Methyl","Ethyl","Hydroxyl","Amino","Carboxyl","Formyl","Cyano","Methoxy","Phenyl","Thiol"];

async function request(actions,lookup=false,signal){
  const response=await fetch("/api/build-molecule",{method:"POST",headers:{"Content-Type":"application/json"},
    body:JSON.stringify({actions,lookup}),signal});
  const data=await response.json();
  if(!response.ok)throw Error(data.error || "Could not edit the molecule.");
  return data;
}

export default function Builder({useMolecule,sendToWorkspace,requestedDestination}){
  const [chosen,choose]=useState(null);
  const [viewing,setViewing]=useState(false);
  useEffect(()=>{choose(null);setViewing(false);},[requestedDestination]);
  const destination=chosen??requestedDestination??"stereochemistry:a";
  const [actions,history]=useState([]),[mol,setMol]=useState(null),[anchor,select]=useState(0);
  const [item,setItem]=useState("C"),[order,setOrder]=useState(1),[other,setOther]=useState(0);
  const [busy,setBusy]=useState(true),[error,setError]=useState(""),[name,setName]=useState("");
  const [reaction,setReaction]=useState("Compare pathways");
  const [shape,setShape]=useState("chain"),[count,setCount]=useState("6");
  const [touchDrag,setTouchDrag]=useState(null);
  const suppressClick=useRef(false);
  const touchStart=useRef(null);
  const lock=useRef(false);
  useEffect(()=>{
    const controller=new AbortController();
    request([],false,controller.signal).then(setMol).catch(e=>{if(!controller.signal.aborted)setError(e.message)})
      .finally(()=>{if(!controller.signal.aborted)setBusy(false)});
    return ()=>controller.abort();
  },[]);
  useEffect(()=>{
    if(!mol)return;
    const controller=new AbortController();
    setName("Looking up name…");
    request(actions,true,controller.signal).then(data=>setName(data.name || "Name unavailable from the naming services."))
      .catch(()=>{if(!controller.signal.aborted)setName("Name lookup unavailable.")});
    return ()=>controller.abort();
  },[mol,actions]);
  async function apply(next){
    if(lock.current)return;
    lock.current=true;setBusy(true);setError("");
    try{
      const value=await request(next);
      setMol(value);history(next);select(value.selected);setOther(value.selected===0?1:0);
    }catch(e){setError(e.message)}finally{lock.current=false;setBusy(false)}
  }
  function attach(fragment,site){
    if(busy)return;
    if(fragment.startsWith("{")){
      try{
        const {structure,element,site:incomingSite}=JSON.parse(fragment);
        apply([...actions,{structure,element,site:incomingSite,anchor:site,order}]);
      }catch{setError("Choose a structure from the chemical library.");}
      return;
    }
    if(["chain","ring","benzene"].includes(fragment)){
      apply([...actions,{scaffold:fragment,count:Number(count),anchor:site,order}]);
    }else if([...elements,...groups].includes(fragment))
      apply([...actions,{anchor:site,item:fragment,order}]);
  }
  function palette(list, attachOnClick=false){
    return <div className="fragmentPalette">{list.map(fragment=><button key={fragment} type="button"
      draggable={!busy} aria-pressed={attachOnClick?undefined:item===fragment} onClick={()=>{if(suppressClick.current){suppressClick.current=false;return;}if(attachOnClick)attach(fragment,anchor);else setItem(fragment)}}
      onDragStart={e=>{e.dataTransfer.setData("application/x-molecular-fragment",fragment);e.dataTransfer.effectAllowed="copy";if(!attachOnClick)setItem(fragment)}}
      onPointerDown={e=>{suppressClick.current=false;if(e.pointerType==="mouse")return;touchStart.current={x:e.clientX,y:e.clientY};e.currentTarget.setPointerCapture(e.pointerId)}}
      onPointerMove={e=>{const start=touchStart.current;if(!start||e.pointerType==="mouse")return;
        if(Math.hypot(e.clientX-start.x,e.clientY-start.y)>6)setTouchDrag({fragment,x:e.clientX,y:e.clientY})}}
      onPointerUp={e=>{const start=touchStart.current;touchStart.current=null;setTouchDrag(null);
        if(!start||Math.hypot(e.clientX-start.x,e.clientY-start.y)<=6)return;
        e.preventDefault();if(attachOnClick)suppressClick.current=true;
        const target=document.elementFromPoint(e.clientX,e.clientY);
        if(target?.closest(".builderModel"))attach(fragment,Number(target.closest("[data-site]")?.dataset.site??anchor))}}
      onPointerCancel={()=>{touchStart.current=null;setTouchDrag(null)}}>{attachOnClick?"Attach "+fragment:fragment}</button>)}</div>;
  }
  const atomOptions=mol?.atoms.map((a,i)=><option key={i} value={i}>{a.symbol} {i+1}</option>);
  return <section className="builder">
    {viewing?<ResultHeader title={name} action="Edit molecule" onEdit={()=>setViewing(false)}/>:
      <div className="resultHeader"><span>Click an atom to attach a fragment or drop one onto it. Drag to rotate.</span>
        <button disabled={busy||!mol} onClick={()=>setViewing(true)}>View molecule</button></div>}
    <div className="builderLayout"><div><div className="drawingArea" aria-busy={busy}>
      {mol && <BuilderModel mol={mol} {...(viewing?{}:{anchor,select,attach,busy})}/>}
      {mol?.hasBenzene && <Resonance/>}
      {busy && <small role="status">Updating model…</small>}
    </div>
    <fieldset className="builderLibrary" hidden={viewing} disabled={busy||!mol}><legend>Search the chemical library</legend>
      <ChemicalLibrary builder actions={(entry,site)=>entry.smiles && <div className="libraryActions">
        <button type="button" onClick={()=>apply([...actions,{structure:entry.smiles}])}>Start with this structure</button>
        <button type="button" onClick={()=>apply([...actions,{structure:entry.smiles,element:!!entry.element,site,anchor,order}])}>Attach to selected atom</button>
      </div>}/>
    </fieldset></div><div className="builderControls">
    <fieldset hidden={viewing} disabled={busy||!mol}>
      <legend>Carbon skeleton</legend>
      <div className="editorFields"><label>Shape<select value={shape} onChange={e=>setShape(e.target.value)}>
        <option value="chain">Carbon chain</option><option value="ring">Carbon ring</option><option value="benzene">Benzene</option></select></label>
        {shape!=="benzene" && <label>Carbon atoms<input type="number" min={shape==="ring"?3:1} max="80" step="1" value={count} onChange={e=>setCount(e.target.value)}/></label>}
        <button onClick={()=>apply([...actions,{scaffold:shape,count:Number(count)}])}>Start with {shape}</button>{palette([shape],true)}</div>
      <small>Start replaces the current structure.</small>
      <h3>Atoms</h3>{palette(elements)}<h3>Functional groups</h3>{palette(groups)}
      {touchDrag && <span className="dragFragment" style={{left:touchDrag.x,top:touchDrag.y}}>{touchDrag.fragment}</span>}
      <div className="editorFields attachmentTools">
      <label>Bond<select value={order} onChange={e=>setOrder(+e.target.value)}>{["Single","Double","Triple"].map((s,i)=><option key={s} value={i+1}>{s}</option>)}</select></label>
      <button onClick={()=>attach(item,anchor)}>Attach {item}</button>
      <button disabled={!actions.length} onClick={()=>apply(actions.slice(0,-1))}>Undo</button>
    </div>
    {mol?.atoms.length>2 && <details><summary>Close a ring</summary><label>Bond attachment site to<select value={other} onChange={e=>setOther(+e.target.value)}>{atomOptions}</select></label>
      <button onClick={()=>apply([...actions,{anchor,other,order}])}>Connect existing atoms</button></details>}
    </fieldset>
    {error && !viewing && <p role="alert">{error}</p>}
    {mol && <>{viewing?<img className="builtStructure" src={mol.image} alt="Built molecule bond-line structure"/>:
      <p><b>IUPAC name</b> <span role="status">{name}</span></p>}
      <div className="sendMolecule">
      <label>Use built molecule in<select value={destination} onChange={e=>choose(e.target.value)}>
        {[["stereochemistry:a","Stereochemistry · molecule A"],["stereochemistry:b","Stereochemistry · molecule B"],
          ["organic-synthesis:reactant","Organic synthesis · starting material"],["organic-synthesis:target","Organic synthesis · target"],
          ["organic-synthesis:forward-reactant","Try a reaction · starting material"],["organic-synthesis:forward-partner","Try a reaction · second molecule"],
          ["organic-synthesis:partner","Organic synthesis · coupling partner"],["structural-isomerism","Structural isomerism · tautomers"],
          ...((requestedDestination?.endsWith(":library") || requestedDestination?.includes(":forward-library-"))?[[requestedDestination,"Chemical library search"]]:[]),
          ...(requestedDestination==="substitution-elimination:substrate"?[[requestedDestination,"Substitution / elimination · substrate"]]:[]),
          ["molecule-search","Molecule search"]].map(([id,label])=><option key={id} value={id}>{label}</option>)}</select></label>
      <button disabled={busy} onClick={()=>{sendToWorkspace(destination,mol.smiles,name);choose(null);}}>Use built molecule</button>
      {useMolecule && <>
        <label>Reaction<select value={reaction} onChange={e=>setReaction(e.target.value)}>
        <option>Compare pathways</option><option>SN1</option><option>SN2</option><option>E1</option><option>E2</option></select></label>
        <button className="primary" disabled={busy} onClick={()=>useMolecule(mol.smiles,reaction)}>Use molecule in reaction conditions</button>
      </>}</div></>}
  </div></div></section>;
}
