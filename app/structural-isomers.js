"use client";
import {useEffect,useRef,useState} from "react";
import {MoleculeInput,MoleculeName} from "./molecule-name";
import ResultHeader from "./result-header";
import {StructurePreview} from "./chemical-library";

const categories=[
  {id:"chain",name:"Chain",description:"The carbon skeleton changes.",pair:["butane","2-methylpropane"],input:"CCCC",partner:"CC(C)C",formula:"C₄H₁₀"},
  {id:"positional",name:"Positional",description:"A group, substituent or multiple bond moves to another position on the same skeleton.",pair:["butan-1-ol","butan-2-ol"],input:"CCCCO",partner:"CCC(C)O",formula:"C₄H₁₀O"},
  {id:"functional",name:"Functional group",description:"The molecules belong to different chemical families, such as aldehydes and ketones.",pair:["propanal","propanone"],input:"CCC=O",partner:"CC(C)=O",formula:"C₃H₆O"},
  {id:"ring",name:"Ring–chain",description:"The number of independent rings changes."},
];
const formulaText=value=>value.replace(/\d/g,d=>"₀₁₂₃₄₅₆₇₈₉"[Number(d)]);
const pageSize=6;

function Structure({card,label}){
  const dialog=useRef(null);
  const [open,setOpen]=useState(false);
  const name=card.name??<MoleculeName structure={card.smiles} fallback={label}/>;
  return <figure className="isomerStructure">
    {card.image?<img src={card.image} alt={"Bond-line structure of "+(card.name??label)}/>:<span className="drawingPlaceholder">Preparing drawing…</span>}
    <figcaption>{name}</figcaption>
    {card.warnings?.map(message=><small className="strainWarning" key={message}>{message}</small>)}
    {card.smiles && <>
      <button type="button" onClick={()=>{setOpen(true);dialog.current.showModal();}}>View in 3D</button>
      <dialog ref={dialog} className="isomerModel" aria-label="Isomer model" onClose={()=>setOpen(false)}>
        <div className="toolbar"><strong>{name}</strong><button type="button" onClick={()=>dialog.current.close()}>Close</button></div>
        {open && <StructurePreview entry={card} standalone/>}
      </dialog>
    </>}
  </figure>;
}

export default function StructuralIsomers({initial="",build}){
  const [value,setValue]=useState(initial),[generated,setGenerated]=useState(!!initial);
  const [result,show]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  const [active,select]=useState("chain"),[page,setPage]=useState(0);
  const [level,setLevel]=useState("alevel");
  const pending=useRef(null);
  useEffect(()=>()=>pending.current?.abort(),[]);
  async function find(input,mode,example,searchLevel=level){
    pending.current?.abort();
    const request=new AbortController();
    pending.current=request;
    setBusy(true);setError("");
    try{
      const response=await fetch("/api/stereo",{method:"POST",headers:{"Content-Type":"application/json"},
        body:JSON.stringify({a:input,b:"",mode,level:searchLevel}),signal:request.signal});
      const data=await response.json();
      if(!response.ok || data.error)throw Error(data.error??"The isomer search could not finish.");
      if(request.signal.aborted)return;
      setPage(0);
      if(data.groups){
        setLevel(data.level);
        if(example){
          data.groups[example.id].sort((a,b)=>Number(b.smiles===example.partner)-Number(a.smiles===example.partner));
        }
        select(example?.id??categories.find(c=>data.groups[c.id].length)?.id??"chain");
      }
      show(data);
    }catch(e){if(!request.signal.aborted)setError(e.message);}
    finally{if(!request.signal.aborted)setBusy(false);}
  }
  function tryExample(input,mode,example){
    setValue(input);setGenerated(true);find(input,mode,example);
  }
  function reset(){pending.current?.abort();setBusy(false);show(null);setError("");}
  const total=result?.groups && Object.values(result.groups).reduce((n,group)=>n+group.length,0);
  const selected=categories.find(c=>c.id===active);
  const cards=result?.groups?.[active]??result?.forms??[];
  const modes=<div className="isomerModes">
    <div role="group" aria-label="Isomer search mode">
      {[["alevel","A-level"],["advanced","Advanced"]].map(([id,label])=>
        <button key={id} type="button" aria-pressed={level===id} disabled={busy}
          onClick={()=>{
            if(id===level)return;
            if(result?.groups)find(result.parent.smiles,"constitutional",null,id);
            else setLevel(id);
          }}>{label}</button>)}
    </div>
    <span>{level==="alevel"?"Keeps aromatic ring systems and filters out selected strained structures and extra rings.":
      "Explores theoretical structures with the same formula. Even unflagged structures may be unstable."}</span>
  </div>;
  return <section className="isomerWorkspace structuralLab">
    {!result && <>
      <h2>Structural isomerism</h2>
      <p>Structural or <strong>constitutional isomers</strong> have the same molecular formula, but their atoms are bonded in a different order.</p>
      <form onSubmit={e=>{e.preventDefault();find(value,"constitutional");}}>
        {modes}
        <fieldset disabled={busy} className="isomerEntry">
          <MoleculeInput label="Molecule" onBuild={build} onPlace={smiles=>{setGenerated(true);setValue(smiles);setError("");}} generated={generated} value={value} required
            placeholder="Enter an IUPAC name or SMILES" maxLength={160}
            onChange={e=>{setGenerated(false);setValue(e.target.value);setError("");}}/>
          <button className="primary" type="submit">Find structural isomers</button>
          <button type="button" disabled={!value.trim()} onClick={()=>find(value,"tautomers")}>Find tautomeric forms</button>
        </fieldset>
      </form>
      <div className="isomerExamples">
        {categories.filter(c=>c.pair).map(c=><button type="button" className="isomerExample" key={c.id} disabled={busy}
          onClick={()=>tryExample(c.input,"constitutional",c)} aria-label={"Explore "+c.name.toLowerCase()+" isomerism with "+c.pair.join(" and ")}>
          <strong>{c.name} isomerism</strong><span className="exampleFormula">{c.formula}</span>
          <span className="examplePair">{c.pair.map(name=><span key={name}>
            <img src={"/isomer-examples/"+name+".svg"} alt={name+" structure"}/>{name}
          </span>)}</span><span className="exampleDescription">{c.description}</span>
        </button>)}
      </div>
      <div className="tautomerExample"><strong>Tautomerism</strong><span>In keto–enol tautomerism, a hydrogen moves and a double bond shifts.</span>
        <button type="button" disabled={busy} onClick={()=>tryExample("CC(C)=O","tautomers")}>Explore propanone and its enol</button></div>
    </>}
    {busy && <p role="status">Finding structures…</p>}
    {error && <p role="alert">{error}</p>}
    {result && <>
      <ResultHeader title={(result.groups?"Structural isomers":"Tautomers")+" · "+formulaText(result.formula)}
        action="Check another molecule" onEdit={reset}/>
      {result.groups && modes}
      {result.groups && <div className="isomerComparison">
        <div className="isomerReference"><h3>Entered molecule</h3><Structure card={result.parent} label="Entered molecule"/>
          <p>{total} {level==="alevel"?"A-level":"theoretical"} {total===1?"alternative":"alternatives"}{!result.complete?" found · partial search":""}</p>
          <button type="button" disabled={busy} onClick={()=>find(value,"tautomers")}>View tautomeric forms</button>
        </div>
        <div className="isomerGallery">
          {result.monosubstituted && <p className="symmetryNote">All six positions on an unsubstituted benzene ring are equivalent. Moving a single substituent around that ring gives the same molecule, so there are no ortho, meta or para alternatives for that group alone.</p>}
          {result.aromatic && !result.monosubstituted && level==="alevel" && <p className="symmetryNote">The aromatic ring system stays intact. Positions related by symmetry count only once.</p>}
          {total===0 && result.complete && <p>No other structures match the {level==="alevel"?"A-level":"Advanced"} rules.{level==="alevel" && " Switch to Advanced to search the full formula."}</p>}
          <div className="categoryChoices" role="group" aria-label="Isomer categories">{categories.map(c=>
            <button type="button" key={c.id} aria-pressed={active===c.id} onClick={()=>{select(c.id);setPage(0);}}>
              {c.name} <b>{result.groups[c.id].length}{!result.complete?"+":""}</b>
            </button>)}</div>
          {total>0 && <p>{selected.description}</p>}
          {!cards.length && (total>0 || !result.complete) && <p>{result.complete?"No isomers in this category.":"No matches in this category within the search limit."}</p>}
          <Gallery cards={cards} page={page} setPage={setPage}/>
        </div>
      </div>}
      {result.forms && <><p>{result.forms.length===1?"One tautomeric form found.":"Possible tautomeric forms, including the entered connectivity. Their relative abundance depends on the conditions."}</p>
        <Gallery cards={cards} page={page} setPage={setPage}/></>}
      {result.groups && <details className="isomerCounting" open={!result.complete}>
        <summary>How the structures are counted</summary>
        {level==="alevel"?<p>A-level keeps the same aromatic ring framework. It allows up to one independent ring or as many as the input already has, whichever is greater. It omits triple bonds and consecutive double bonds in rings smaller than eight atoms, double bonds in three- and four-membered rings, and selected bridgehead double bonds. These teaching filters can exclude real compounds.</p>:
          <p>Advanced allows changes to the aromatic framework and ring count. Warnings highlight common sources of angle strain. A drawing alone cannot establish whether a compound can be isolated.</p>}
        {!result.complete && <p>This is a partial search. Each count is a lower bound for this formula.</p>}
        <p>The search enumerates connected, neutral structures with ordinary valences. It counts each connectivity once and excludes the entered molecule. Rotations and stereoisomers share a connectivity. Some valence-valid candidates may be short-lived.</p>
        <p>Each structure is compared with the entered molecule. When several features change, the grouping checks ring count first, then functional groups, then the carbon skeleton. Remaining differences are positional. The separate tautomer view can include structures from these groups.</p>
      </details>}
    </>}
  </section>;
}

function Gallery({cards,page,setPage}){
  const [images,setImages]=useState({}),[error,setError]=useState(""),[retry,setRetry]=useState(0);
  const visible=cards.slice(page*pageSize,(page+1)*pageSize);
  const missing=JSON.stringify(visible.filter(c=>!c.image && !images[c.smiles]).map(c=>c.smiles));
  useEffect(()=>{
    setError("");
    const structures=JSON.parse(missing);
    if(!structures.length)return;
    const request=new AbortController();
    async function draw(){
      try{
        const res=await fetch("/api/stereo",{method:"POST",headers:{"Content-Type":"application/json"},
          body:JSON.stringify({mode:"draw-isomers",structures}),signal:request.signal});
        const data=await res.json();
        if(!res.ok)throw Error(data.error??"Could not load the drawings.");
        if(!request.signal.aborted)setImages(prev=>({...prev,...data.images}));
      }catch(e){if(!request.signal.aborted)setError(e.message);}
    }
    draw();
    return ()=>request.abort();
  },[missing,retry]);
  return <>
    {error && <p role="alert">{error} <button type="button" onClick={()=>setRetry(retry+1)}>Retry drawings</button></p>}
    <div className="isomerCards">{visible.map((card,i)=>
      <Structure key={card.smiles} card={{...card,image:card.image??images[card.smiles]}} label={"Structure "+(page*pageSize+i+1)}/>)}</div>
    {cards.length>pageSize && <nav className="isomerPages" aria-label="Structure pages">
      <button type="button" disabled={!page} onClick={()=>setPage(page-1)}>Previous</button>
      <span>Page {page+1} of {Math.ceil(cards.length/pageSize)}</span>
      <button type="button" disabled={(page+1)*pageSize>=cards.length} onClick={()=>setPage(page+1)}>Next</button>
    </nav>}
  </>;
}
