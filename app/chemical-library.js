"use client";
import {MoleculeNames,MoleculeInput,resolveName} from "./molecule-name";
import {useEffect,useState} from "react";
import BuilderModel from "./builder-model";
import ResultHeader from "./result-header";
import conditions from "../route_rules.json";

export const fragmentType="application/x-molecular-fragment";
const conditionNames=Object.fromEntries(conditions.map(c=>[c.id,c.reagent]));
const previews=new Map();

async function json(url,options){
  const response=await fetch(url,options);
  const data=await response.json();
  if(!response.ok)throw Error(data.error||"The request failed.");
  return data;
}

function Examples({smiles}){
  const [open,setOpen]=useState(false),[state,setState]=useState(null);
  useEffect(()=>{
    if(!open)return;
    const controller=new AbortController();
    json("/api/library?"+new URLSearchParams({smiles}),{signal:controller.signal})
      .then(data=>setState(data)).catch(e=>{if(!controller.signal.aborted)setState({error:e.message});});
    return ()=>controller.abort();
  },[open,smiles]);
  return <div className="libraryExamples"><button type="button" aria-expanded={open}
    onClick={()=>{setState(null);setOpen(!open);}}>{open?"Hide":"Show"} ORD examples</button>
    {open && (!state?<small role="status">Finding recorded reactions…</small>:state.error?<p role="alert">{state.error}</p>:
      state.examples.length?<><p>Reported reactions containing this compound as an input. Inputs can include solvents and catalysts.</p>
        <ul>{state.examples.map(ex=><li key={ex.id}><span>Inputs</span> <MoleculeNames structures={ex.inputs}/>
          <span>Products</span> <MoleculeNames structures={ex.products}/>
          <div className="recordProducts">{ex.productImages.map((src,i)=><img key={i} src={src} alt={"Recorded product "+(i+1)}/>)}</div>
          <a href={ex.url} target="_blank" rel="noreferrer">Open ORD record</a></li>)}</ul>
        <small>Open Reaction Database contributors · CC BY-SA 4.0</small></>:<p>No matching ORD records found.</p>)}
  </div>;
}

function StructurePreview({entry,site,setSite,builder,standalone}){
  const [model,setModel]=useState(null),[error,setError]=useState("");
  useEffect(()=>{
    if(!entry.smiles)return;
    if(previews.has(entry.smiles)){setModel(previews.get(entry.smiles));return;}
    const controller=new AbortController();
    const timer=setTimeout(()=>{
      json("/api/build-molecule",{method:"POST",signal:controller.signal,headers:{"Content-Type":"application/json"},
        body:JSON.stringify({actions:[{structure:entry.smiles}]})}).then(data=>{
          if(previews.size>=50)previews.delete(previews.keys().next().value);
          previews.set(entry.smiles,data);setModel(data);
        }).catch(e=>{if(!controller.signal.aborted)setError(e.message);});
    },140);
    return ()=>{clearTimeout(timer);controller.abort();};
  },[entry.smiles]);
  if(!model)return <small role="status">{error||"Preparing model…"}</small>;
  const selectable=builder && !entry.smiles.includes(".");
  return <><BuilderModel mol={model} preview={!standalone} anchor={site} select={selectable?setSite:undefined}/>
    {selectable && model.atoms.length>1 && <small>Click an atom to choose where this molecule attaches. {site!=null && <button type="button" onClick={()=>setSite(null)}>Use first available atom</button>}</small>}</>;
}

export default function ChemicalLibrary({builder=false,standalone=false,actions,onAttach,build,built,initialQuery="",initialStructure=""}){
  const [picked,setPicked]=useState(null);
  const [scope,setScope]=useState("All");
  const [generated,setGenerated]=useState(Boolean(initialStructure));
  const [query,setQuery]=useState(initialStructure||initialQuery),[mode,setMode]=useState("name"),[state,setState]=useState(null);
  const results=(state?.results??[]).filter(entry=>!standalone || scope==="All" ||
    (scope==="Planner supported"?entry.rules.length>0:entry.donor));
  useEffect(()=>{if(built){setMode("name");setGenerated(true);setQuery(built.smiles);setActive(null);setSite(null);}},[built]);
  const [active,setActive]=useState(null),[site,setSite]=useState(null);
  const [previewOpen,setPreviewOpen]=useState(false);
  useEffect(()=>{
    const controller=new AbortController();
    const timer=setTimeout(async()=>{
      const term=generated?(await resolveName(query)??query):query.trim();
      if(controller.signal.aborted)return;
      json("/api/library?"+new URLSearchParams({q:term,mode}),{signal:controller.signal})
        .then(setState).catch(e=>{if(!controller.signal.aborted)setState({error:e.message});});
    },query?350:0);
    return ()=>{clearTimeout(timer);controller.abort();};
  },[query,mode,generated]);
  function reset(){setState(null);setActive(null);setSite(null);setPreviewOpen(false);setPicked(null);}
  function choose(entry){if(active!==entry){setActive(entry);setSite(null);}}
  const target=picked || (builder && mode==="name" && state?.results?.find(entry=>entry.name.toLowerCase()===query.trim().toLowerCase()));
  const displayQuery=picked && mode==="name"?picked.name:query;
  function edit(e){
    if(e.target.value===query && !generated){setPicked(null);setActive(null);setSite(null);return;}
    reset();setGenerated(false);setQuery(e.target.value);
  }
  return <div className={"chemicalLibrary"+(standalone?" moleculeSearch":"")}>
    {standalone && active?<ResultHeader title={active.name} action="New molecule search" onEdit={()=>setActive(null)}/>:<>
    <div className="chemicalFields">{builder?<div className="moleculeField">
      <label htmlFor="builder-chemical-query">Search chemicals</label>
      <div className="inlineAttach">
        <input id="builder-chemical-query" type="search" maxLength={100} value={displayQuery} onChange={edit}
          placeholder={mode==="role"?"e.g. reducing agent":"e.g. ethanol"}/>
        <button type="button" disabled={!target?.smiles} title={target?"Attach "+target.name:undefined}
          onClick={()=>{choose(target);setPicked(target);onAttach(target,target===active?site:null);}}>Attach</button>
      </div>
    </div>:<MoleculeInput label="Search chemicals" onBuild={mode==="name"?build:undefined} generated={generated} type="search" maxLength={100} value={query} placeholder={mode==="role"?"e.g. reducing agent":"e.g. ethanol or DMP"}
      onChange={edit}/>}
    <label>Search by <select value={mode} onChange={e=>{reset();setMode(e.target.value);}}>
      <option value="name">Name or synonym</option><option value="role">Chemical role</option></select></label></div>
    {state?.warnings?.map(w=><small role="status" key={w}>{w}</small>)}
    {!state?<small role="status">Searching the library…</small>:state.error?<p role="alert">{state.error}</p>:
      <>{standalone && <div className="libraryFilter" role="group" aria-label="Filter search results">
        {["All","Planner supported","Substitution reagents"].map(label=>
          <button type="button" key={label} aria-pressed={scope===label} onClick={()=>setScope(label)}>{label}</button>)}
        <output>{results.length} {results.length===1?"result":"results"}</output>
      </div>}
      <div className="chemicalResults" aria-label="Chemical search results">{results.map(entry=>
        <button type="button" key={entry.name+"|"+entry.smiles} aria-pressed={active===entry}
          draggable={builder && !!entry.smiles} onDragStart={e=>{
            e.dataTransfer.setData(fragmentType,JSON.stringify({structure:entry.smiles,element:!!entry.element,site:active===entry?site:null}));
            e.dataTransfer.effectAllowed="copy";
          }} onFocus={standalone||picked?undefined:()=>choose(entry)} onMouseEnter={standalone||picked?undefined:()=>choose(entry)}
          onClick={()=>{choose(entry);if(builder)setPicked(entry);}}>
          {entry.name}<small>{entry.rules.length?"Planner supported":entry.donor?"Substitution reagent":"Reference only"}</small></button>)}</div>
        {!results.length && <small>{state.results.length?"No matches in this filter. Select All to see the other results.":"No matching chemicals. Try another name or role."}</small>}</>}
    </>}
    {active && <div className="chemicalPreview" key={active.name+"|"+active.smiles}>
      {!standalone && <strong>{active.name}</strong>}
      {builder && active.smiles && <button type="button" aria-expanded={previewOpen} onClick={()=>setPreviewOpen(!previewOpen)}>{previewOpen?"Hide":"Show"} structure preview</button>}
      {active.smiles && (!builder || previewOpen) && <div><StructurePreview entry={active} site={site} setSite={setSite} builder={builder} standalone={standalone}/></div>}
      <div>
      {standalone && active.smiles && <p><b>IUPAC name</b> · <MoleculeNames structures={[active.smiles]}/></p>}
      {active.roles.length>0 && <small>{active.roles.join(" · ")}</small>}
      <small>{active.sources.map((s,i)=><span key={s.name}>{i>0?" · ":""}{s.url?<a href={s.url} target="_blank" rel="noreferrer">{s.name}</a>:s.name}</span>)}</small>
      {active.rules.length>0 && <small>Planner conditions · {active.rules.map(id=>conditionNames[id]).join(" / ")}</small>}
      {actions?.(active,site)}
      {active.smiles && <Examples smiles={active.smiles}/>}
      </div>
    </div>}
    <small className="libraryCredit">Chemical roles and names from <a href="https://www.ebi.ac.uk/chebi/about">ChEBI (CC BY 4.0)</a> and compound records from <a href="https://pubchem.ncbi.nlm.nih.gov/">PubChem</a>.</small>
  </div>;
}
