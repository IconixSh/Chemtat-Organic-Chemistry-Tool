"use client";
import {MoleculeInput,MoleculeName,MoleculeNames} from "./molecule-name";
import {useEffect,useRef,useState} from "react";
import ConditionPicker from "./condition-picker";
import catalog from "./reaction-catalog";
import namedReactions from "../named_reactions.json";
import Resonance from "./resonance";
import ChemicalLibrary from "./chemical-library";
import {elementColor} from "./element-colors";
import RouteAtoms from "./route-atoms";

async function post(path,body,signal){
  const response=await fetch(path,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(body),signal});
  const result=await response.json();
  if(!response.ok)throw Error(result.error||"The server could not complete the request.");
  return result;
}

function BondAnimation({step,sequence=false}){
  const [projection,setProjection]=useState(false);
  const [t,seek]=useState(0),[playing,play]=useState(false);
  const [held,hold]=useState(false);
  const panel=useRef(null);
  const [enlarged,enlarge]=useState(false);
  useEffect(()=>{
    const sync=()=>enlarge(document.fullscreenElement===panel.current);
    document.addEventListener("fullscreenchange",sync);
    return ()=>document.removeEventListener("fullscreenchange",sync);
  },[]);
  const count=step.stages?.length??1;
  const duration=sequence || count>1?100*count:100;
  useEffect(()=>{
    if(!playing)return;
    if(t>=duration){play(false);return;}
    const timer=setTimeout(()=>{
      const boundary=(Math.floor(t/100)+1)*100;
      const next=Math.min(duration,t+1,boundary);
      seek(next);
      if(next===boundary && next<duration){play(false);hold(true);}
    },35);
    return ()=>clearTimeout(timer);
  },[t,playing,duration,sequence]);
  const stageNumber=Math.min(count-1,Math.floor(t*count/duration))-(held?1:0);
  const stage=step.stages?.[stageNumber];
  const model=stage?.model??step.animation;
  const f=t*count/duration-stageNumber,{start,end,symbols,before,after}=model;
  const positions=start.map((a,i)=>{
    const b=end[i];return !a?(b??[0,0,0]):!b?a:a.map((v,k)=>v*(1-f)+b[k]*f);
  });
  const [yaw,turn]=useState(.45),[pitch,tilt]=useState(.25);
  const project=([x,y,z])=>[x*Math.cos(yaw)+z*Math.sin(yaw), y*Math.cos(pitch)+(x*Math.sin(yaw)-z*Math.cos(yaw))*Math.sin(pitch)];
  const allPoints=[...start,...end].filter(Boolean).map(project);
  const bounds=[0,1].map(k=>[Math.min(...allPoints.map(p=>p[k])),Math.max(...allPoints.map(p=>p[k]))]);
  const [[xmin,xmax],[ymin,ymax]]=bounds;
  const scale=Math.min(54,460/Math.max(1,xmax-xmin),210/Math.max(1,ymax-ymin));
  const pts=positions.map(project).map(([x,y])=>[250+(x-(xmin+xmax)/2)*scale,125-(y-(ymin+ymax)/2)*scale]);
  const edges=new Map();
  for(const [key,list] of [["before",before],["after",after]]){
    for(const [a,b,n] of list){
      const id=[Math.min(a,b),Math.max(a,b)].join("-");
      const edge=edges.get(id)??{a,b,before:0,after:0};edge[key]=n;edges.set(id,edge);
    }
  }
  return <div className="routeAnimation" ref={panel}>
    {sequence && <h3>{stage.label}</h3>}
    <div className="routeAnimTools"><strong>{stage?.reagent??step.reagent}</strong>
    {typeof document!=="undefined" && document.fullscreenEnabled && <button onClick={()=>enlarged?document.exitFullscreen():panel.current?.requestFullscreen() }>{enlarged?"Exit full screen":"Full screen"}</button>}</div>
    {stage && <div className="routeStageTabs">{step.stages.map((s,i)=><button key={s.label} aria-pressed={stageNumber===i} onClick={()=>{play(false);hold(false);seek(i*duration/count);}}>{i+1}. {s.label}</button>)}</div>}
    <p>{stage?.action??model.action??step.rationale}</p>
    {(stage?.roles??step.reagentRoles)?.length>0 && <details><summary>Reagents and conditions for this step</summary><ul>{(stage?.roles??step.reagentRoles).map((r,i)=><li key={i}><b>{r.name}</b> · {r.formula} · {r.role}</li>)}</ul></details>}
    {model.annotations?.filter(n=>n.detail).map(n=><p key={n.atom}><b>{n.label}.</b> {n.detail}</p>)}
    {!!model.reagentAtoms?.length && <small>{model.contextReagent?`Teal marks ${model.contextReagent}. Gold marks the atoms whose bonding changes. The reagent is shown for context because its individual transfers are unresolved.`:"Teal marks atoms from the reagent or partner. Gold marks reacting substrate atoms."}</small>}
    <button onClick={()=>setProjection(!projection)}>{projection?"Show 3D atoms":"Show projected bonds"}</button>
    {!projection && <RouteAtoms model={model} fraction={f}/>}
    {projection && <svg role="img" aria-label="Projected atom and bond changes" viewBox="0 0 500 250">
      {Array.from(edges,([id,{a,b,before:n,after:m}])=>{
        const [x,y]=pts[a],[u,v]=pts[b],len=Math.hypot(u-x,v-y)||1;
        const total=Math.ceil(Math.max(n,m));
        return <g key={id}>{Array.from({length:total},(_,i)=>{
          const old=Math.min(1,Math.max(0,n-i)),next=Math.min(1,Math.max(0,m-i));
          const offset=i*4,dx=(v-y)*offset/len,dy=(x-u)*offset/len;
          return <line key={i} x1={x+dx} y1={y+dy} x2={u+dx} y2={v+dy}
            stroke={old===next?"#546560":next>old?"#167762":"#b55735"} strokeWidth="2.8"
            strokeDasharray={old!==next && f>0 && f<1?"6 3":undefined} opacity={old*(1-f)+next*f}/>;
        })}</g>;
      })}
      {pts.map(([x,y],i)=><g key={i} opacity={!start[i]?(end[i]?f:0):!end[i]?1-f:1}>
        <circle cx={x} cy={y} r="8" fill={elementColor(symbols[i])}/><text x={x} y={y+4} textAnchor="middle" fontSize="11" fill="white">{symbols[i]}</text></g>)}
      {model.annotations?.map(n=> (start[n.atom] || end[n.atom]) && <text key={n.atom} x={pts[n.atom][0]+8} y={pts[n.atom][1]-10} className="transferLabel">{n.label}</text>)}
    </svg>}
    <div className="timeline"><button onClick={()=>{if(t>=duration)seek(0);hold(false);play(!playing);}}>{playing?"Pause":held?"Continue to next stage":sequence?"Play sequence":"Play bond changes"}</button>
      <input type="range" aria-label={sequence?"Reaction sequence timeline":"Step animation timeline"} min="0" max={duration} step="any" value={t} onChange={e=>{play(false);hold(false);seek(+e.target.value);}}/><output>{Math.round(t*100/duration)}%</output></div>
    {!!model.bondChanges?.length && <details><summary>Bonds changing in this stage</summary>
      <p>{model.bondChanges.join(" · ")}. Select an atom in the 3D view to see its number.</p></details>}
    {projection && <><label>Orbit <input type="range" min="-3.14" max="3.14" step=".02" value={yaw} onChange={e=>turn(+e.target.value)}/></label>
    <label>Tilt <input type="range" min="-1.57" max="1.57" step=".02" value={pitch} onChange={e=>tilt(+e.target.value)}/></label></>}
    <small>{model.spatial?"Drag to orbit and scroll to zoom. Motion interpolates modeled endpoint structures.":"Planar coordinates were used where a 3D conformer was unavailable."} Small white atoms are hydrogen. Green bonds form and rust bonds break. Atoms entering or leaving the modeled structures fade. Elementary intermediates and byproducts require separate mechanism data.</small>
  </div>;
}

function Precedent({reactant,target}){
  const [record,show]=useState(null),[busy,setBusy]=useState(false);
  async function find(){
    setBusy(true);
    try{show(await post("/api/plan",{reactant,target,mode:"precedent"}));}
    catch(e){show({message:e.message});}
    finally{setBusy(false);}
  }
  return <div><button type="button" disabled={busy} onClick={find}>{busy?"Checking reaction records…":"Find experimental precedent"}</button>
    {record && <p role="status">{record.message} {record.url && <a href={record.url}>Open reaction record</a>}</p>}
    {record?.inputs && <details><summary>Recorded participants</summary><p><MoleculeNames structures={record.inputs}/></p>{record.image && <img src={record.image} alt="Product identified in the reaction record"/>}</details>}</div>;
}

function MechanismStep({step,MechanismViewer}){
  const [full,setFull]=useState(null),[error,setError]=useState(""),[compare,setCompare]=useState(false);
  useEffect(()=>{
    const controller=new AbortController();
    async function load(){
      try{
      const result=await post("/api/predict",{substrate:step.mechanismSubstrate??step.reactant,reaction:step.mechanism,nucleophile:"Hydroxide",nucleophileSmiles:step.donor,
        solvent:step.solvent??(step.mechanism==="E2"?"Ethanol":"Water"),strength:"strong",temperature:step.mechanism==="E2"?"High":"Normal"},controller.signal);
      const row=result.rows.find(r=>r.smiles===step.product && r.family===step.mechanism && r.frames.length);
      if(!row)throw Error("An exact mechanism trajectory is unavailable for this product. The view shows mapped endpoints.");
      if(!controller.signal.aborted)setFull({...result,rows:[{...row,percent:null}],scores:{},explanations:{},context:step.rationale,uncertainties:result.uncertainties});
      }catch(e){if(!controller.signal.aborted)setError(e.message);}
    }
    load();
    return ()=>controller.abort();
  },[step]);
  return <div className="routeMechanism">
    {full && <button onClick={()=>setCompare(!compare)}>{compare?"Show 3D mechanism":"Compare reactant and product atoms"}</button>}
    {error && <p role="status">{error}</p>}
    {compare || error?<BondAnimation step={step}/>:full?<MechanismViewer result={full}/>:<p role="status">Preparing the {step.mechanism} mechanism…</p>}
  </div>;
}

function ReactionScheme({step,onReason,expanded,reasonId}){
  const arrow=<><strong className="schemeFormula">{step.reagentFormula}</strong><b aria-hidden="true">⟶</b><small>{step.reagent}</small></>;
  return <div className="formulaScheme" aria-label="Reaction scheme">
    <div>{step.structures.map((src,i)=><figure key={i}><img src={src} alt={"Input structure "+(i+1)}/><figcaption>{step.inputFormulas[i]}</figcaption></figure>)}</div>
    {onReason?<button type="button" className="schemeArrow" aria-expanded={expanded} aria-controls={reasonId} onClick={onReason}>{arrow}<small>Why this reagent?</small></button>
      :<div className="schemeArrow">{arrow}</div>}
    <figure><img src={step.image} alt="Product structure"/><figcaption>{step.productFormula}</figcaption></figure>
  </div>;
}

function NamedScheme({name}){
  const [result,setResult]=useState(null);
  useEffect(()=>{
    const request=new AbortController();
    post("/api/plan",{mode:"worksheet-scheme",topic:name},request.signal)
      .then(data=>{if(!request.signal.aborted)setResult(data);})
      .catch(e=>{if(!request.signal.aborted)setResult({error:e.message});});
    return ()=>request.abort();
  },[name]);
  if(!result)return <p role="status">Drawing the reaction…</p>;
  if(result.error)return <p role="alert">{result.error}</p>;
  if(result.compound)return <figure className="referenceMolecule"><img src={result.image} alt={name}/><figcaption>{result.compound}</figcaption></figure>;
  return result.steps.map((step,i)=><ReactionScheme key={i} step={step}/>);
}

function RouteStep({step,number,MechanismViewer,forward=false,onContinue,continueLabel="Use product as starting material",collapsed=false,schemeOnly=false}){
  const [showReason,setShowReason]=useState(false),[expanded,expand]=useState(!collapsed && number===1);
  const reasonId=(forward?"forward-reason-":"reason-")+number;
  return <li><h3>{!forward && number+". "}{step.title}</h3><small>{step.evidence??(step.publication?"Reported":"Predicted")}</small><p><MoleculeName structure={step.product} fallback={step.name && step.name!==step.product?step.name:step.productFormula}/></p>

    {step.publication && <a href={step.publication}>Open source record</a>}
    {step.worksheetTopics?.map(topic=><details key={topic.name}><summary>{topic.name}</summary><p>{topic.explanation}</p></details>)}
    {onContinue && <button type="button" onClick={()=>onContinue(step.product)}>{continueLabel}</button>}
    <Precedent reactant={step.reactant} target={step.product}/>
    <div className="routeStepOptions">
    <ReactionScheme step={step} onReason={()=>setShowReason(!showReason)} expanded={showReason} reasonId={reasonId}/>
    {!forward && <aside className="routeAlternatives"><strong>Alternative reagents</strong>
      {step.alternatives?.length?step.alternatives.map(a=><details key={a.reagent}><summary>{a.reagent}</summary>{a.rationale}</details>):<p>No other enabled reagent gives this product in one modeled step.</p>}
    </aside>}</div>
    <div id={reasonId} hidden={!showReason}><strong>{step.preference??step.evidence}</strong><p>{step.rationale??step.title} {step.selectionReason} {step.reference && <a href={step.reference}>Reaction background</a>}</p></div>
    {step.hasBenzene && <Resonance/>}
    {!!step.competingProducts?.length && <section className="productComparison" aria-label="Competing alkenes">{step.competingProducts.map(p=>
      <details key={p.smiles} open={p.productRank==="Predicted major"}><summary>{p.productRank}{p.smiles===step.product?" · selected route":""}<img className="productThumb" src={p.image} alt="Competing alkene structure"/></summary>
        <img src={p.image} alt="Competing alkene structure"/><p>{p.rankReason}</p></details>)}</section>}
    {!schemeOnly && step.animation && <button aria-expanded={expanded} onClick={()=>expand(!expanded)}>{expanded?"Hide atom animation":"Animate step in 3D"}</button>}
    {!schemeOnly && expanded && step.animation && (step.mechanism?<MechanismStep step={step} MechanismViewer={MechanismViewer}/>:<BondAnimation step={step}/>)}
  </li>;
}

function SequenceAnimation({steps}){
  const stages=steps.flatMap((step,i)=>{
    const phases=step.stages?.length?step.stages:[{model:step.animation}];
    return phases.map(phase=>({
      label:"Step "+(i+1)+" · "+(phase.label??step.title),
      reagent:phase.reagent??step.reagent,
      action:phase.action??phase.model.action??step.rationale,
      roles:step.reagentRoles,
      model:phase.model
    }));
  });
  return <section aria-label="3D reaction sequence"><h2>3D reaction sequence</h2>
    <BondAnimation sequence step={{stages}}/></section>;
}

function ForwardReaction({MechanismViewer,built,build}){
  const [form,setForm]=useState({reactant:"",partner:"",groups:[{id:0,conditions:[]}]});
  const [result,show]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  const nextGroup=useRef(1);
  function change(key,value,generated=false){
    setForm(prev=>({...prev,[key]:value,generated:{...prev.generated,[key]:generated}}));
    show(null);setError("");
  }
  useEffect(()=>{
    if(["forward-reactant","forward-partner"].includes(built?.slot))change(built.slot.slice(8),built.smiles,true);
  },[built]);
  async function predict(picks={}){
    setBusy(true);setError("");show(null);
    try{const response=await post("/api/plan",{...form,groups:form.groups.map(g=>g.conditions),picks,mode:"forward"});show({...response,picks});}
    catch(e){setError(e.message);}
    finally{setBusy(false);}
  }
  return <div className="grid routePlanner"><form onSubmit={e=>{e.preventDefault();predict();}}><fieldset disabled={busy}>
    <legend>Try a reaction</legend>
    {[["reactant","Starting material"],["partner","Second molecule (optional)"]].map(([key,label])=>
      <MoleculeInput key={key} label={label} onBuild={()=>build("forward-"+key)} required={key==="reactant"} maxLength={160} placeholder="IUPAC name or SMILES"
        generated={form.generated?.[key]} value={form[key]} onChange={e=>change(key,e.target.value)}/>)}
    <p>Add reagents to the same step to apply them together. Each new step starts with the preceding product.</p>
    {form.groups.map((group,index)=><fieldset key={group.id} className="reagentGroup">
      <legend>Step {index+1}</legend>
      <ConditionPicker value={group.conditions} onChange={value=>change("groups",form.groups.map((g,i)=>i===index?{...g,conditions:value}:g))}/>
      <details><summary>Choose from the chemical library</summary><ChemicalLibrary build={()=>build("forward-library-"+group.id)}
        built={built?.slot==="forward-library-"+group.id?built:null} actions={entry=><div className="libraryActions">
        {index===0 && entry.smiles && <button type="button" onClick={()=>change("partner",entry.smiles,true)}>Use as second molecule</button>}
        {entry.rules.map(id=><button type="button" key={id} onClick={()=>change("groups",form.groups.map((g,i)=>i===index?{...g,conditions:[...g.conditions,id]}:g))}>Use {catalog.find(c=>c.id===id).reagent}</button>)}
      </div>}/></details>
      {index>0 && <button type="button" onClick={()=>{
        const order=[...form.groups];[order[index-1],order[index]]=[order[index],order[index-1]];change("groups",order);
      }}>Move step earlier</button>}
      {form.groups.length>1 && <button type="button" onClick={()=>change("groups",form.groups.filter((_,i)=>i!==index))}>Remove step {index+1}</button>}
    </fieldset>)}
    <button type="button" onClick={()=>change("groups",[...form.groups,{id:nextGroup.current++,conditions:[]}])}>Add next step</button>
    <button className="primary">{busy?"Predicting…":"Predict products"}</button>
  </fieldset></form><section className="analysis" aria-busy={busy}><h2>Possible products</h2>
    {!result && !error && <p>Choose a starting material and either a reagent condition or a second molecule. Each result shows one possible reaction under the indicated conditions.</p>}
    {error && <p role="alert">{error}</p>}{result?.message && <p role="status">{result.message}</p>}

    {result?.stages?.length>0 && <ol className="routeSteps">{result.stages.map((step,i)=><RouteStep key={i} step={step} number={i+1} collapsed schemeOnly MechanismViewer={MechanismViewer}/>)}</ol>}
    {!!result?.outcomes.length && <ul className="routeSteps">{result.outcomes.map((step,i)=><RouteStep key={step.product+step.reagent} step={step}
      number={i+1} forward schemeOnly={Boolean(result.stages?.length) || result.outcomes.length===1} collapsed={!!result.stages?.length} continueLabel={result.branchStep!=null?"Choose this outcome":"Use product as starting material"} onContinue={product=>{if(result.branchStep!=null){predict({...result.picks,[result.branchStep]:i});return;}setForm({reactant:product,partner:"",groups:[{id:0,conditions:[]}],generated:{reactant:true}});show(null);}} MechanismViewer={MechanismViewer}/>)}</ul>}
    {(result?.stages?.length>0 || result?.outcomes.length===1) && <SequenceAnimation steps={[...(result.stages??[]),...(result.outcomes.length===1?result.outcomes:[])]}/>}
  </section></div>;
}

const synthesisTabs=[["planner","Plan a synthesis"],["forward","Try a reaction"],["named","Search named reactions"]];

export default function RoutePlanner({MechanismViewer,built,build}){
  const [tab,setTab]=useState("planner");
  const [topic,chooseTopic]=useState(""),[filter,filterTopics]=useState("");
  const matches=namedReactions.filter(r=>r.name.toLowerCase().includes(filter.trim().toLowerCase()))
    .sort((a,b)=>a.name.localeCompare(b.name));
  const selected=matches.find(r=>r.name===topic)??matches[0];
  const [form,setForm]=useState({reactant:"",target:"ethanoic acid",partner:"",depth:6});
  const [result,setResult]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  useEffect(()=>{if(built?.slot.startsWith("forward-"))setTab("forward");else if(built){if(built.slot!=="library")change(built.slot,built.smiles,true);setTab("planner");}},[built]);
  const active=useRef(null);
  useEffect(()=>()=>active.current?.abort(),[]);
  function change(key,value,generated=false){setForm(prev=>({...prev,[key]:value,generated:{...prev.generated,[key]:generated}}));setError("");setResult(null);}
  async function submit(e){
    e.preventDefault();setBusy(true);setResult(null);setError("");
    const controller=new AbortController();active.current=controller;
    try{setResult(await post("/api/plan",form,controller.signal));}
    catch(e){if(!controller.signal.aborted)setError(e.message);}
    finally{if(!controller.signal.aborted)setBusy(false);}
  }
  return <><div className="synthesisTabs" role="tablist" aria-label="Organic synthesis">
    {synthesisTabs.map(([id,label],i)=>
      <button key={id} type="button" id={id+"-tab"} role="tab" aria-selected={tab===id}
        aria-controls={id+"-panel"} tabIndex={tab===id?0:-1} onClick={()=>setTab(id)}
        onKeyDown={e=>{
          if(!["ArrowLeft","ArrowRight","Home","End"].includes(e.key))return;
          e.preventDefault();
          const next=e.key==="Home"?"planner":e.key==="End"?"named":synthesisTabs[(i+(e.key==="ArrowLeft"?2:1))%3][0];
          setTab(next);document.getElementById(next+"-tab").focus();
        }}>{label}</button>)}
  </div>
  <div role="tabpanel" aria-labelledby="forward-tab" id="forward-panel" hidden={tab!=="forward"}><ForwardReaction MechanismViewer={MechanismViewer} built={built} build={build}/></div>
  <div role="tabpanel" aria-labelledby="named-tab" id="named-panel" hidden={tab!=="named"}>
    <label>Search by reaction name<input type="search" value={filter} onChange={e=>filterTopics(e.target.value)} placeholder="e.g. Grignard"/></label>
    {selected?<><label>Matching reactions<select value={selected.name} onChange={e=>chooseTopic(e.target.value)}>
      {matches.map(r=><option key={r.name}>{r.name}</option>)}</select></label>
      <p>{selected.explanation}</p>
      {tab==="named" && <NamedScheme key={selected.name} name={selected.name}/>}
      {selected.start && <button type="button" onClick={()=>{
        setForm({generated:{reactant:true,target:true},reactant:selected.start,target:selected.target,partner:"",depth:selected.ids.length,reagents:selected.ids,libraryReagents:[]});
        setResult(null);setError("");setTab("planner");document.getElementById("planner-tab").focus();
      }}>Use in synthesis planner</button>}</>:<p role="status">No matching reactions.</p>}
  </div>
  <div role="tabpanel" aria-labelledby="planner-tab" id="planner-panel" hidden={tab!=="planner"}>
  <div className="grid routePlanner"><form onSubmit={submit}><fieldset disabled={busy}>
    <legend>Route conditions</legend>
    {[["target","Target product"],["reactant","Starting material"],["partner","Coupling partner (optional)"]].map(([key,label])=>
      <MoleculeInput key={key} label={label} onBuild={()=>build(key)} generated={form.generated?.[key]} placeholder="IUPAC name or SMILES" maxLength={160} required={key!=="partner"} value={form[key]} onChange={e=>change(key,e.target.value)}/>)}
    <label>Maximum steps<select value={form.depth} onChange={e=>change("depth",+e.target.value)}>{[1,2,3,4,5,6].map(n=><option key={n}>{n}</option>)}</select></label>
    <fieldset><legend>Reagent library</legend>
      <p>{form.reagents===undefined?"The planner can choose any modeled library condition.":"Selected reagents: "+[...form.reagents.map(id=>catalog.find(g=>g.id===id).reagent),...(form.libraryReagents??[]).map(r=>r.name)].filter(Boolean).join(", ")}</p>
      {form.reagents!==undefined && <button type="button" onClick={()=>{setForm({...form,reagents:undefined,libraryReagents:[]});setResult(null);setError("");}}>Use full library</button>}
      <ChemicalLibrary build={()=>build("library")} built={built?.slot==="library"?built:null} actions={entry=><div className="libraryActions">
        {entry.rules.map(id=><button type="button" key={id} disabled={form.reagents?.includes(id)}
          onClick={()=>change("reagents",[...(form.reagents??[]),id])}>Use {catalog.find(g=>g.id===id).reagent}</button>)}
        {entry.donor && <button type="button" onClick={()=>{setForm({...form,reagents:form.reagents??[],libraryReagents:[...(form.libraryReagents??[]).filter(r=>r.smiles!==entry.smiles),{name:entry.name,smiles:entry.smiles}]});setResult(null);setError("");}}>Use as substitution reagent</button>}
        {entry.smiles && [["reactant","Starting material"],["target","Target product"],["partner","Coupling partner"]].map(([key,label])=>
          <button type="button" key={key} onClick={()=>change(key,entry.smiles,true)}>Use as {label.toLowerCase()}</button>)}
      </div>}/></fieldset>
    <button className="primary">{busy?"Searching…":"Find route"}</button>
  </fieldset></form>
  <section className="analysis" aria-busy={busy}><h2>Reaction sequence</h2>
    {error && <p role="alert">{error}</p>}
    {!result && !error && <p>{busy?"Checking reachable intermediates…":"Enter a starting material and target. Select reagents to restrict this conversion."}</p>}
    {result?.message && <p role="status">{result.message}</p>}
    {result?.steps.length===0 && result.visited>0 && <Precedent reactant={form.reactant} target={form.target}/>}
    {!!result?.steps.length && <><p>{result.steps.length}-step route.</p>
      <ol className="routeSteps">{result.steps.map((step,i)=><RouteStep key={i} step={step} number={i+1} MechanismViewer={MechanismViewer}/>)}</ol></>}
    <small>The search matches functional groups and exact target graphs, including specified stereochemistry. Site selectivity, reagent compatibility, yields and experimental feasibility require review. A partner can supply the second reactant for esterification or Suzuki coupling.</small>
  </section></div></div></>;
}
