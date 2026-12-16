"use client";
import {MoleculeInput,MoleculeNames,resolveName} from "./molecule-name";
import {useEffect,useState} from "react";
import {FloatingMolecules} from "./benzene-home";
import SendMolecule from "./send-molecule";
import BuilderModel from "./builder-model";
import ResultHeader from "./result-header";
import conditions from "../route_rules.json";

export const fragmentType="application/x-molecular-fragment";
const conditionNames=Object.fromEntries(conditions.map(c=>[c.id,c.reagent]));
const previews=new Map();

export function SearchLanding({children}){
  return <div className="chemicalLibrary moleculeSearch searchLanding">
    <FloatingMolecules search/>
    {children}
  </div>;
}

async function json(url,options){
  const response=await fetch(url,options);
  const data=await response.json();
  if(!response.ok)throw Error(data.error||"The request failed.");
  return data;
}

function useStructure(entry,immediate=false){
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
    },immediate?0:140);
    return ()=>{clearTimeout(timer);controller.abort();};
  },[entry.smiles,immediate]);
  return {model,error};
}

export function StructurePreview({entry,site,setSite,builder,standalone}){
  const {model,error}=useStructure(entry);
  if(!model)return <small role="status">{error||"Preparing model…"}</small>;
  const selectable=builder && !entry.smiles.includes(".");
  return <><BuilderModel mol={model} preview={!standalone} anchor={site} select={selectable?setSite:undefined}/>
    {selectable && model.atoms.length>1 && <small>Click an atom to choose where this molecule attaches. {site!=null && <button type="button" onClick={()=>setSite(null)}>Use first available atom</button>}</small>}</>;
}

function MoleculeProfile({entry,sendToWorkspace}){
  const {model,error}=useStructure(entry,true);
  const conditions=[...new Set(entry.rules.map(id=>conditionNames[id]).filter(Boolean))];
  return <div className="moleculeProfile">
    <dl>
      {entry.smiles && <><dt>IUPAC name</dt><dd><MoleculeNames structures={[entry.smiles]}/></dd></>}
      {model && <>
        <dt>Molecular formula</dt><dd className="searchFormula">{model.formula.split(/([+-]\d*$|\d+)/).map((part,i)=>
          /^[+-]/.test(part)?<sup key={i}>{part.slice(1)}{part[0]}</sup>:/^\d/.test(part)?<sub key={i}>{part}</sub>:part)}</dd>
        <dt>Molar mass</dt><dd>{model.molarMass.toFixed(2)} g/mol</dd>
      </>}
      <dt>Sources</dt><dd>{entry.sources.map(s=><div key={s.name}>{s.url?<a href={s.url} target="_blank" rel="noreferrer">{s.name}</a>:s.name}</div>)}</dd>
    </dl>
    <div className="focusModel">
      {model?<BuilderModel mol={model} flyIn horizontalTools/>:
        <p role="status">{error || (entry.smiles?"Preparing model...":"No structure is available for this record.")}</p>}
    </div>
    <div className="profileActions">
      {entry.smiles && <SendMolecule source="molecule-search" sendToWorkspace={sendToWorkspace} smiles={entry.smiles} name={entry.name}/>}
      <dl>
      {entry.roles.length>0 && <><dt>Chemical roles</dt><dd>{entry.roles.join(", ")}</dd></>}
      <dt>Reaction support</dt>
      <dd>{entry.rules.length?"Planner supported":entry.donor?"Substitution reagent":"Reference only"}</dd>
      {conditions.length>0 && <><dt>Planner conditions</dt><dd><ul>{conditions.map(name=><li key={name}>{name}</li>)}</ul></dd></>}
      </dl>
    </div>
  </div>;
}

export default function ChemicalLibrary({sendToWorkspace,builder=false,standalone=false,actions,onAttach,built,initialQuery="",initialStructure="",placement}){
  const [picked,setPicked]=useState(null);
  const [scope,setScope]=useState("All");
  const [generated,setGenerated]=useState(Boolean(initialStructure));
  const [query,setQuery]=useState(initialStructure||initialQuery),[mode,setMode]=useState("name"),[state,setState]=useState(null);
  const idle=!query.trim();
  const [limit,setLimit]=useState(6);
  const results=(state?.results??[]).filter(entry=>!standalone || scope==="All" ||
    (scope==="Planner supported"?entry.rules.length>0:entry.donor));
  useEffect(()=>{if(built){setMode("name");setGenerated(true);setQuery(built.smiles);setActive(null);setSite(null);}},[built]);
  const [active,setActive]=useState(null),[site,setSite]=useState(null);
  const [previewOpen,setPreviewOpen]=useState(false);
  useEffect(()=>{
    if(idle)return;
    const controller=new AbortController();
    const timer=setTimeout(async()=>{
      const term=generated?(await resolveName(query)??query):query.trim();
      if(controller.signal.aborted)return;
      json("/api/library?"+new URLSearchParams({q:term,mode}),{signal:controller.signal})
        .then(setState).catch(e=>{if(!controller.signal.aborted)setState({error:e.message});});
    },query?350:0);
    return ()=>{clearTimeout(timer);controller.abort();};
  },[query,mode,generated,idle]);
  function reset(){setLimit(6);setState(null);setActive(null);setSite(null);setPreviewOpen(false);setPicked(null);}
  function choose(entry){if(active!==entry){setActive(entry);setSite(null);}}
  const target=picked || (builder && mode==="name" && state?.results?.find(entry=>entry.name.toLowerCase()===query.trim().toLowerCase()));
  const displayQuery=picked && mode==="name"?picked.name:query;
  function edit(e){
    placement?.cancel();
    if(e.target.value===query && !generated){setPicked(null);setActive(null);setSite(null);return;}
    if(!e.target.value.trim()){setMode("name");setScope("All");}
    reset();setGenerated(false);setQuery(e.target.value);
  }
  const Container=standalone?SearchLanding:"div";
  return <Container className="chemicalLibrary">
    {standalone && active?<ResultHeader title={active.name} action="New molecule search" onEdit={()=>{reset();setGenerated(false);setQuery("");setMode("name");setScope("All");}}/>:<>
    <div className="chemicalFields" data-idle={idle}>{builder?<div className="moleculeField">
      <label htmlFor="builder-chemical-query">Search chemicals</label>
      <div className="inlineAttach">
        <input id="builder-chemical-query" type="search" maxLength={100} value={displayQuery} onChange={edit}
          placeholder={mode==="role"?"e.g. reducing agent":"e.g. ethanol"}/>
        <button type="button" disabled={!target?.smiles} title={target?"Attach "+target.name:undefined}
          onClick={()=>{choose(target);setPicked(target);onAttach(target,target===active?site:null);}}>Attach</button>
      </div>
    </div>:<MoleculeInput label="Search chemicals" onPlace={smiles=>{
      placement?.cancel();reset();setMode("name");setGenerated(true);setQuery(smiles);
    }} generated={generated} type="search" maxLength={100} value={query} placeholder={mode==="role"?"Search by chemical role":placement?"Search reagents by name or role":"Search chemicals by name or role"}
      onChange={edit}/>}
    {!idle && <label>Search by <select value={mode} onChange={e=>{placement?.cancel();reset();setMode(e.target.value);}}>
      <option value="name">Name or synonym</option><option value="role">Chemical role</option></select></label>}</div>
    {!idle && <>
    {state?.warnings?.map(w=><small role="status" key={w}>{w}</small>)}
    {!state?<small role="status">Searching the library…</small>:state.error?<p role="alert">{state.error}</p>:
      <>{standalone && <div className="libraryFilter" role="group" aria-label="Filter search results">
        {["All","Planner supported","Substitution reagents"].map(label=>
          <button type="button" key={label} aria-pressed={scope===label} onClick={()=>{setScope(label);setLimit(6);}}>{label}</button>)}
        <output>{results.length} {results.length===1?"result":"results"}</output>
      </div>}
      <div className="chemicalResults" aria-label="Chemical search results">{results.slice(0,limit).map(entry=>
        <button type="button" key={entry.name+"|"+entry.smiles} aria-pressed={active===entry}
          draggable={builder && !!entry.smiles} onDragStart={e=>{
            e.dataTransfer.setData(fragmentType,JSON.stringify({structure:entry.smiles,element:!!entry.element,site:active===entry?site:null}));
            e.dataTransfer.effectAllowed="copy";
          }} {...placement?.dragProps(entry)}
          onFocus={standalone||picked||placement?.selected?undefined:()=>choose(entry)}
          onMouseEnter={standalone||picked||placement?.selected?undefined:()=>choose(entry)}
          onClick={()=>{choose(entry);if(builder)setPicked(entry);placement?.select(entry);}}>
          {entry.name}<small>{placement?.hint?.(entry) ?? (entry.rules.length?"Planner supported":entry.donor?"Substitution reagent":"Reference only")}</small></button>)}</div>
        {results.length>limit && <button className="moreMatches" type="button" onClick={()=>setLimit(n=>n+6)}>Show more matches</button>}
        {!results.length && <small>{state.results.length?"No matches in this filter. Select All to see the other results.":"No matching chemicals. Try another name or role."}</small>}</>}
    </>}
    </>}
    {standalone && active && <MoleculeProfile sendToWorkspace={sendToWorkspace} key={active.name+"|"+active.smiles} entry={active}/>}
    {!standalone && active && <div className="chemicalPreview" key={active.name+"|"+active.smiles} {...placement?.dragProps(active)}>
      <strong>{active.name}</strong>
      {builder && active.smiles && <button type="button" aria-expanded={previewOpen} onClick={()=>setPreviewOpen(!previewOpen)}>{previewOpen?"Hide":"Show"} structure preview</button>}
      {active.smiles && (!builder || previewOpen) && <div><StructurePreview entry={active} site={site} setSite={setSite} builder={builder} standalone={standalone}/></div>}
      <div>
      {active.roles.length>0 && <small>{active.roles.join(" · ")}</small>}
      <small>{active.sources.map((s,i)=><span key={s.name}>{i>0?" · ":""}{s.url?<a href={s.url} target="_blank" rel="noreferrer">{s.name}</a>:s.name}</span>)}</small>
      {active.rules.length>0 && <small>Planner conditions · {active.rules.map(id=>conditionNames[id]).join(" / ")}</small>}
      {actions?.(active,site)}
      </div>
    </div>}
    {!idle && <small className="libraryCredit">Chemical roles and names from <a href="https://www.ebi.ac.uk/chebi/about">ChEBI (CC BY 4.0)</a> and compound records from <a href="https://pubchem.ncbi.nlm.nih.gov/">PubChem</a>.</small>}
  </Container>;
}
