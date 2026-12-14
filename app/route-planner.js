"use client";
import {MoleculeInput,MoleculeName,MoleculeNames} from "./molecule-name";
import {Fragment,useEffect,useId,useMemo,useRef,useState} from "react";
import FullscreenButton from "./fullscreen-button";
import ResultHeader from "./result-header";
import ConditionPicker from "./condition-picker";
import catalog from "./reaction-catalog";
import namedReactions from "../named_reactions.json";
import Resonance from "./resonance";
import ChemicalLibrary from "./chemical-library";
import {elementColor} from "./element-colors";
import RouteAtoms from "./route-atoms";
import {ElementStrip,Glyph,StudioRail,Tool} from "./studio";
import {ChemicalLink,chemicalText,sceneReferences} from "./chemical-references";

async function post(path,body,signal){
  const response=await fetch(path,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(body),signal});
  const result=await response.json();
  if(!response.ok)throw Error(result.error||"The server could not complete the request.");
  return result;
}

function BondAnimation({step,steps,MechanismViewer}){
  const sequence=!!steps;
  const command=useRef(null);
  const [layers,setLayers]=useState({labels:true,layers:true,panel:true,grid:false});
  const toggle=name=>setLayers(v=>({...v,[name]:!v[name]}));
  const [projection,setProjection]=useState(false);
  const [t,seek]=useState(0),[playing,play]=useState(false);
  const [held,hold]=useState(false);
  const [reason,setReason]=useState(null),[mechanism,showMechanism]=useState(false);
  const reasonId=useId();
  const panel=useRef(null);
  const [enlarged,enlarge]=useState(false);
  const toggleFullscreen=async()=>{
    if(enlarged){
      if(document.fullscreenElement===panel.current)await document.exitFullscreen();
      else enlarge(false);
    }else{
      try{await panel.current.requestFullscreen();}
      catch{enlarge(true);} // Fill the viewport if the browser disallows native fullscreen.
    }
  };
  useEffect(()=>{
    const sync=()=>enlarge(!!panel.current && document.fullscreenElement===panel.current);
    const escape=e=>{if(e.key==="Escape" && !document.fullscreenElement)enlarge(false);};
    document.addEventListener("fullscreenchange",sync);
    document.addEventListener("keydown",escape);
    return ()=>{
      document.removeEventListener("fullscreenchange",sync);
      document.removeEventListener("keydown",escape);
    };
  },[]);
  const count=step.stages?.length??1;
  const duration=100*count;
  function jump(i,product=false){
    play(false);
    hold(product && i<count-1);
    seek((product?i+1:i)*100);
  }
  useEffect(()=>{
    if(!playing)return;
    if(panel.current?.closest("[hidden]")){play(false);return;}
    if(t>=duration){play(false);return;}
    const timer=setTimeout(()=>{
      const boundary=(Math.floor(t/100)+1)*100;
      const next=Math.min(duration,t+1,boundary);
      seek(next);
      if(next===boundary && next<duration){play(false);hold(true);}
    },35);
    return ()=>clearTimeout(timer);
  },[t,playing,duration,sequence]);
  const stageNumber=Math.min(count-1,Math.floor(t/100))-(held?1:0);
  const stage=step.stages?.[stageNumber];
  const model=stage?.model??step.animation;
  const f=t/100-stageNumber,{start,end,symbols,before,after}=model;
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
  const reaction=stage?.reaction??step;
  const refs=useMemo(()=>sceneReferences(model,reaction.reagentRoles),[model,reaction.reagentRoles]);
  const [selection,setSelection]=useState(null);
  const selected=selection?.model===model?selection:null;
  function highlight(target){
    play(false);
    if((target.element && selected?.element===target.element) || (selected?.atoms===target.atoms && selected.term===target.term)){setSelection(null);return;}
    if(!target.atoms.length && stage){
      // A condition can belong to a later workup within the same reaction.
      for(const [i,other] of step.stages.entries()){
        if(other.number!==stage.number || other.model===model)continue;
        const mapped=sceneReferences(other.model,reaction.reagentRoles).get(target.term);
        if(mapped?.atoms.length){
          jump(i,mapped.endpoint==="end");
          setSelection({model:other.model,...mapped});
          return;
        }
      }
    }
    setSelection({model,...target});
    if(!target.atoms.length)return;
    if(target.endpoint==="end" || (f===0 && target.atoms.every(i=>!start[i])))jump(stageNumber,true);
    else if(target.endpoint==="start" || (f===1 && target.atoms.every(i=>!end[i])))jump(stageNumber);
  }
  const linked=text=>chemicalText(text,refs,selected?.atoms,highlight);
  const selectStep=(index,part)=>{
    const selected=steps[index];
    const product=part==="product";
    const at=product?step.stages.findLastIndex(s=>s.number===index+1):step.stages.findIndex(s=>s.number===index+1);
    jump(at,product);
    setReason(part==="arrow"?selected:null);
    if(part==="arrow")setLayers(v=>({...v,panel:true}));
  };
  const showPhases=count>1 && (enlarged || !sequence || reaction.stages?.length>1);
  const notes=<>
    {sequence && <><h3>{stage.label}</h3>
      <p>{reaction.evidence??(reaction.publication?"Reported":"Predicted")} · <MoleculeName structure={reaction.product} fallback={reaction.productFormula}/></p>
      </>}
    <strong>{linked(stage?.reagent??step.reagent)}</strong>
    <p>{linked(stage?.action??model.action??step.rationale)}</p>
    {selected && <p className="highlightStatus" role="status">{selected.caption??("Highlighted · "+selected.term)}</p>}
    {sequence && <details id={reasonId} open={reason===reaction}>
      <summary onClick={e=>{e.preventDefault();setReason(reason===reaction?null:reaction);}}>Why this reagent?</summary>
      {reaction.preference && reaction.preference!=="Introductory textbook choice" && <strong>{reaction.preference}</strong>}
      <p>{linked(reaction.rationale)} {linked(reaction.selectionReason)} {reaction.reference && <a href={reaction.reference}>Reaction background</a>}</p>
    </details>}
    {sequence && <StepDetails key={stage.number} step={reaction} linked={linked}/>}
    <details><summary>Bond changes, conditions and evidence</summary>
      {model.annotations?.filter(n=>n.detail).map(n=><p key={n.atom}><b><ChemicalLink
        target={n.atoms?{term:n.label,atoms:n.atoms,endpoint:n.endpoint}:refs.get(n.label)}
        selected={selected?.atoms} onSelect={highlight}>{n.label}</ChemicalLink>.</b> {linked(n.detail)}</p>)}
      {!!reaction.reagentRoles?.length && <ul>{reaction.reagentRoles.map((r,i)=><li key={i}><b>{linked(r.name)}</b> · {linked(r.formula)} · {linked(r.role)}</li>)}</ul>}
      {sequence && <Precedent key={stage.number} reactant={reaction.reactant} target={reaction.product}/>}
      <p>Green bonds form and rust bonds break.</p>
    </details>
    {!!model.reagentAtoms?.length && <small>{model.contextReagent?`Teal marks ${model.contextReagent}. Gold marks the atoms whose bonding changes. The reagent is shown for context because its individual transfers are unresolved.`:"Teal marks atoms from the reagent or partner. Gold marks reacting substrate atoms."}</small>}
  </>;
  if(mechanism)return <><button onClick={()=>showMechanism(false)}>Back to sequence</button>
    <MechanismStep step={reaction} MechanismViewer={MechanismViewer}/></>;
  return <div className={"routeAnimation"+(enlarged?" enlarged":"")+(sequence?" studioSequence":"")} ref={panel}>
    {sequence && !enlarged && <RouteLine steps={steps} current={stage.number-1} onSelect={selectStep} reasonId={reasonId}/>}
    <div className="routeAnimTools">
    {sequence && <><b className="stageCounter">Step {stage.number} / {steps.length}</b>
      <ElementStrip model={model} selected={selected} highlight={highlight}/></>}
    {showPhases && <div className="routeStageTabs" aria-label="Reaction stages">{step.stages.map((s,i)=>
      (enlarged || s.number===stage.number) &&
      <button key={i} title={s.label} aria-label={s.label} aria-pressed={stageNumber===i}
        onClick={()=>jump(i)}>{s.shortLabel??s.label}</button>)}</div>}
    {sequence && !enlarged && reaction.mechanism && <button onClick={()=>{play(false);showMechanism(true);}}>Explore {reaction.mechanism} mechanism</button>}
    <button className="projectionToggle" onClick={()=>setProjection(!projection)}><Glyph name={projection?"cube":"ring"}/>{projection?"3D atoms":"Projected bonds"}</button>
    </div>
    <div className="reactionStage" data-grid={layers.grid} data-labels={layers.labels} data-panel={layers.panel}>
    {sequence && <StudioRail {...{command,projection,layers,toggle}}/>}
    <FullscreenButton expanded={enlarged} onClick={toggleFullscreen}/>
    {!projection && <RouteAtoms command={command} halosVisible={layers.layers} model={model} fraction={f} selection={selected} onSelect={highlight}>{notes}</RouteAtoms>}
    {projection && <div className="stageNotes">{notes}
      <label>Orbit <input type="range" min="-3.14" max="3.14" step=".02" value={yaw} onChange={e=>turn(+e.target.value)}/></label>
      <label>Tilt <input type="range" min="-1.57" max="1.57" step=".02" value={pitch} onChange={e=>tilt(+e.target.value)}/></label>
    </div>}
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
        {selected?.atoms.includes(i) && <circle cx={x} cy={y} r="11" fill="none" stroke="#6749a9" strokeWidth="2.5"/>}
        <circle cx={x} cy={y} r="8" fill={elementColor(symbols[i])}/><text x={x} y={y+4} textAnchor="middle" fontSize="11" fill={symbols[i]==="H"?"var(--ink)":"white"}>{symbols[i]}</text></g>)}
      {model.annotations?.map(n=> (start[n.atom] || end[n.atom]) && <text key={n.atom} x={pts[n.atom][0]+8} y={pts[n.atom][1]-10} className="transferLabel">{n.label}</text>)}
    </svg>}
    <div className="timeline">
      {sequence && count>1 && <div className="stageTrack" role="group" aria-label="Timeline chapters">
        {step.stages.map((s,i)=><button type="button" key={i} title={s.label} aria-label={"Jump to "+s.label}
          aria-current={stageNumber===i?"step":undefined} onClick={()=>jump(i)}>
          <span>{s.shortLabel}</span> {s.reagent}
        </button>)}
      </div>}
      {sequence && <Tool name="prev" label="Previous stage" disabled={!stageNumber && !t} onClick={()=>jump(Math.max(0,stageNumber-1))}/>}
      <button className="playSequence" onClick={()=>{if(t>=duration)seek(0);hold(false);play(!playing);}}><Glyph name={playing?"pause":"play"}/>{playing?"Pause":held?"Continue to next stage":sequence?"Play sequence":"Play bond changes"}</button>
      {sequence && <Tool name="next" label="Next stage" disabled={t>=duration} onClick={()=>stageNumber+1<count?jump(stageNumber+1):jump(stageNumber,true)}/>}
      <input type="range" aria-label={sequence?"Reaction sequence timeline":"Step animation timeline"} min="0" max={duration} step="any" value={t} onChange={e=>{play(false);hold(false);seek(+e.target.value);}}/><output>{Math.round(t*100/duration)}%</output></div>
    </div>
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

function RouteLine({steps,current,onSelect,reasonId}){
  const strip=useRef(null);
  useEffect(()=>{
    const row=strip.current;
    const selected=row.querySelector('[aria-current="step"]');
    if(!selected)return;
    // Follow the timeline without scrolling the page or losing keyboard focus.
    const center=()=>{row.scrollLeft=selected.offsetLeft+(selected.offsetWidth-row.clientWidth)/2;};
    const observer=new ResizeObserver(center);
    observer.observe(row);
    center();
    return ()=>observer.disconnect();
  },[current]);
  const Cell=onSelect?"button":"div";
  const structure=(index,src,formula,product=false)=>{
    const label="Step "+(index+1)+(product?" product":" input")+" · "+formula;
    return <Cell className="lineCompound" title={label} aria-label={label}
      onClick={onSelect && (()=>onSelect(index,product?"product":"input"))}>
      <img src={src} alt={product?"Product structure":"Input structure"}/><span>{formula}</span>
    </Cell>;
  };
  return <div className="routeLine" role="group" aria-label="All reaction steps" ref={strip}>
    {steps.map((step,i)=>{
      // Only share an intermediate when its structure matches, including stereochemistry.
      const shared=i && steps[i-1].product ? step.inputSmiles.indexOf(steps[i-1].product) : -1;
      return <Fragment key={i}>
        {i>0 && shared<0 && <span className="lineDivider" aria-hidden="true"/>}
        {step.structures.map((src,j)=>j!==shared && <Fragment key={j}>
          {(shared>=0 || j>0) && <span aria-hidden="true">+</span>}
          {structure(i,src,step.inputFormulas[j])}
        </Fragment>)}
        <Cell className="lineArrow" aria-current={current===i?"step":undefined} aria-controls={reasonId}
          title={onSelect?"View step "+(i+1)+" and explain this reagent":step.reagent}
          onClick={onSelect && (()=>onSelect(i,"arrow"))}>
          <span><small>Step {i+1}</small><strong>{step.reagentFormula}</strong></span>
          <i aria-hidden="true"/><small>{step.reagent}</small>
        </Cell>
        {structure(i,step.image,step.productFormula,true)}
      </Fragment>;
    })}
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
  return <RouteLine steps={result.steps}/>;
}

function StepDetails({step,linked}){
  return <>
    {step.publication && <a href={step.publication}>Open source record</a>}
    {step.worksheetTopics?.map(topic=><details key={topic.name}><summary>{topic.name}</summary><p>{linked(topic.explanation)}</p></details>)}
    {step.alternatives && <details><summary>Alternative reagents</summary>
      {step.alternatives.length?step.alternatives.map(a=><details key={a.reagent}><summary>{a.reagent}</summary><p>{a.rationale}</p></details>):
        <p>No other enabled reagent gives this product in one modeled step.</p>}
    </details>}
    {step.hasBenzene && <Resonance/>}
    {!!step.competingProducts?.length && <details><summary>Major and minor products</summary>
      <div className="productComparison">{step.competingProducts.map(p=>
        <details key={p.smiles} open={p.productRank==="Predicted major"}>
          <summary>{p.productRank}{p.smiles===step.product?" · selected route":""}<img className="productThumb" src={p.image} alt="Competing alkene structure"/></summary>
          <img src={p.image} alt="Competing alkene structure"/><p>{p.rankReason}</p>
        </details>)}</div>
    </details>}
  </>;
}

function SequenceAnimation({steps,MechanismViewer}){
  const stages=steps.flatMap((reaction,i)=>{
    const phases=reaction.stages?.length?reaction.stages:[{model:reaction.animation}];
    return phases.map((phase,j)=>({
      number:i+1,reaction,
      shortLabel:"Step "+(i+1)+(phases.length>1?"."+(j+1):""),
      label:"Step "+(i+1)+" · "+(phase.label??reaction.title),
      reagent:phase.reagent??reaction.reagent,
      action:phase.action??phase.model.action??reaction.rationale,
      model:phase.model
    }));
  });
  return <section className="synthesisSequence" aria-label="3D reaction sequence">
    <BondAnimation steps={steps} step={{stages}} MechanismViewer={MechanismViewer}/>
  </section>;
}

function ForwardReaction({MechanismViewer,built,build}){
  const [form,setForm]=useState({reactant:"",partner:"",groups:[{id:0,conditions:[]}]});
  const [result,show]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  const nextGroup=useRef(1);
  const [outcome,setOutcome]=useState(0);
  const product=result?.outcomes[outcome];
  const steps=[...(result?.stages??[]),...(product?[product]:[])];
  function change(key,value,generated=false){
    setForm(prev=>({...prev,[key]:value,generated:{...prev.generated,[key]:generated}}));
    show(null);setError("");
  }
  useEffect(()=>{
    if(["forward-reactant","forward-partner"].includes(built?.slot))change(built.slot.slice(8),built.smiles,true);
    if(built?.slot.startsWith("forward-library-")){show(null);setError("");}
  },[built]);
  async function predict(picks={}){
    setBusy(true);setError("");show(null);setOutcome(0);
    try{const response=await post("/api/plan",{...form,groups:form.groups.map(g=>g.conditions),picks,mode:"forward"});show({...response,picks});}
    catch(e){setError(e.message);}
    finally{setBusy(false);}
  }
  function continueReaction(){
    if(result.branchStep!=null){predict({...result.picks,[result.branchStep]:outcome});return;}
    setForm({reactant:product.product,partner:"",groups:[{id:nextGroup.current++,conditions:[]}],generated:{reactant:true}});
    show(null);
  }
  return <div className="routePlanner" aria-busy={busy}>
  <form hidden={steps.length>0} onSubmit={e=>{e.preventDefault();predict();}}><fieldset disabled={busy}>
    <div className="pairedInputs">
    {[["reactant","Starting material"],["partner","Second molecule (optional)"]].map(([key,label])=>
      <MoleculeInput key={key} label={label} onBuild={()=>build("forward-"+key)} required={key==="reactant"} maxLength={160} placeholder="IUPAC name or SMILES"
        generated={form.generated?.[key]} value={form[key]} onChange={e=>change(key,e.target.value)}/>)}
    </div>
    <div className="stepActions">
      <p>Reagents in one step act together. Each new step starts with the previous product.</p>
      <button type="button" onClick={()=>change("groups",[...form.groups,{id:nextGroup.current++,conditions:[]}])}>Add next step</button>
      <button className="primary">{busy?"Predicting…":"Predict products"}</button>
    </div>
    {error && <p role="alert">{error}</p>}
    {!steps.length && result?.message && <p role="status">{result.message}</p>}
    <div className="reagentGroups">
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
    </div>
  </fieldset></form>
  {!!steps.length && <>
    <ResultHeader title={product?<MoleculeName structure={product.product} fallback={product.productFormula}/>:"Partial sequence"}
      action="Predict new reaction" onEdit={()=>show(null)}>
      {result.outcomes.length>1 && <label className="outcomePicker">Possible products
        <select value={outcome} onChange={e=>setOutcome(Number(e.target.value))}>
          {result.outcomes.map((s,i)=><option key={i} value={i}><MoleculeName structure={s.product} fallback={s.productFormula}/> · {s.reagent}</option>)}
        </select></label>}
      {product && <button onClick={continueReaction}>{result.branchStep!=null?"Choose this outcome":"Use product as starting material"}</button>}
    </ResultHeader>
    {result.message && result.message!=="Final product after the selected sequence." && <p role="status">{result.message}</p>}
    <SequenceAnimation key={outcome} steps={steps} MechanismViewer={MechanismViewer}/>
  </>}
  </div>;
}

const synthesisTabs=[["studio","Studio"],["planner","Plan a synthesis"],["forward","Try a reaction"],["named","Search named reactions"]];

function StudioExample({MechanismViewer}){
  const [result,setResult]=useState(null),[error,setError]=useState(""),[retry,again]=useState(0);
  useEffect(()=>{
    const controller=new AbortController();
    setError("");
    post("/api/plan",{mode:"forward",reactant:"bromobenzene",groups:[
      ["component:Mg","component:(C₂H₅)₂O"],["component:CH₃CHO"],["component:H₂O"]
    ]},controller.signal).then(data=>{
      if(!data.outcomes?.length)throw Error(data.message||"Example unavailable.");
      setResult([...(data.stages??[]),data.outcomes[0]]);
    }).catch(err=>{if(!controller.signal.aborted)setError(err.message);});
    return ()=>controller.abort();
  },[retry]);
  return <div className="routePlanner">
    <div className="exampleBar"><h2>Grignard synthesis</h2><span>Example</span>
      <small>Select a molecule to pause there or an arrow to explore the reagent.</small></div>
    {error?<p role="alert">{error} <button onClick={()=>again(v=>v+1)}>Retry</button></p>:
      result?<SequenceAnimation steps={result} MechanismViewer={MechanismViewer}/>:<p role="status">Building the 3D sequence…</p>}
  </div>;
}

export default function RoutePlanner({MechanismViewer,built,build}){
  const [tab,setTab]=useState(built?"planner":"studio");
  const [topic,chooseTopic]=useState(""),[filter,filterTopics]=useState("");
  const matches=namedReactions.filter(r=>r.name.toLowerCase().includes(filter.trim().toLowerCase()))
    .sort((a,b)=>a.name.localeCompare(b.name));
  const selected=matches.find(r=>r.name===topic);
  const [form,setForm]=useState({reactant:"",target:"ethanoic acid",partner:"",depth:6});
  const [result,setResult]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  useEffect(()=>{
    if(!built)return;
    if(built.slot.startsWith("forward-"))setTab("forward");
    else{
      if(built.slot==="library"){setResult(null);setError("");}
      else change(built.slot,built.smiles,true);
      setTab("planner");
    }
  },[built]);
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
  return <><div className="workspaceTitle"><h1>Organic synthesis</h1>
  <div className="synthesisTabs" role="tablist" aria-label="Organic synthesis">
    {synthesisTabs.map(([id,label],i)=>
      <button key={id} type="button" id={id+"-tab"} role="tab" aria-selected={tab===id}
        aria-controls={id+"-panel"} tabIndex={tab===id?0:-1} onClick={()=>setTab(id)}
        onKeyDown={e=>{
          if(!["ArrowLeft","ArrowRight","Home","End"].includes(e.key))return;
          e.preventDefault();
          const n=synthesisTabs.length;
          const next=e.key==="Home"?synthesisTabs[0][0]:e.key==="End"?synthesisTabs[n-1][0]:synthesisTabs[(i+(e.key==="ArrowLeft"?-1:1)+n)%n][0];
          setTab(next);document.getElementById(next+"-tab").focus();
        }}>{label}</button>)}
  </div></div>
  <div role="tabpanel" aria-labelledby="studio-tab" id="studio-panel" hidden={tab!=="studio"}>
    <StudioExample MechanismViewer={MechanismViewer}/>
  </div>
  <div role="tabpanel" aria-labelledby="forward-tab" id="forward-panel" hidden={tab!=="forward"}><ForwardReaction MechanismViewer={MechanismViewer} built={built} build={build}/></div>
  <div role="tabpanel" aria-labelledby="named-tab" id="named-panel" hidden={tab!=="named"}>
    {!selected?<><label>Search by reaction name<input type="search" value={filter} onChange={e=>filterTopics(e.target.value)}
      onKeyDown={e=>{if(e.key==="Enter" && matches.length)chooseTopic(matches[0].name);}} placeholder="e.g. Grignard"/></label>
      <div className="nameResults">{matches.map(r=><button key={r.name} type="button" onClick={()=>chooseTopic(r.name)}>{r.name}</button>)}</div>
      {!matches.length && <p role="status">No matching reactions.</p>}</>:
      <><ResultHeader title={selected.name} action="Search another reaction" onEdit={()=>chooseTopic("")}>
      {selected.start && <button type="button" onClick={()=>{
        setForm({generated:{reactant:true,target:true},reactant:selected.start,target:selected.target,partner:"",depth:selected.ids.length,reagents:selected.ids,libraryReagents:[]});
        setResult(null);setError("");setTab("planner");document.getElementById("planner-tab").focus();
      }}>Use in synthesis planner</button>}</ResultHeader>
      <p>{selected.explanation}</p>
      {tab==="named" && <NamedScheme key={selected.name} name={selected.name}/>}</>}
  </div>
  <div role="tabpanel" aria-labelledby="planner-tab" id="planner-panel" hidden={tab!=="planner"}>
  <div className="routePlanner" aria-busy={busy}>
  <form hidden={!!result?.steps.length} onSubmit={submit}><fieldset disabled={busy}>
    <div className="plannerFields"><div>
    <h2>Route conditions</h2>
    {[["target","Target product"],["reactant","Starting material"],["partner","Coupling partner (optional)"]].map(([key,label])=>
      <MoleculeInput key={key} label={label} onBuild={()=>build(key)} generated={form.generated?.[key]} placeholder="IUPAC name or SMILES" maxLength={160} required={key!=="partner"} value={form[key]} onChange={e=>change(key,e.target.value)}/>)}
    <label>Maximum steps<select value={form.depth} onChange={e=>change("depth",+e.target.value)}>{[1,2,3,4,5,6].map(n=><option key={n}>{n}</option>)}</select></label>
    <button className="primary">{busy?"Searching…":"Find route"}</button>
    {error && <p role="alert">{error}</p>}
    {result?.steps.length===0 && <><p role="status">{result.message}</p>
      {result.visited>0 && <Precedent reactant={form.reactant} target={form.target}/>}</>}
    </div><div><h2>Reagent library</h2>
      <p>{form.reagents===undefined?"The planner can choose any modeled library condition.":"Selected reagents: "+[...form.reagents.map(id=>catalog.find(g=>g.id===id).reagent),...(form.libraryReagents??[]).map(r=>r.name)].filter(Boolean).join(", ")}</p>
      {form.reagents!==undefined && <button type="button" onClick={()=>{setForm({...form,reagents:undefined,libraryReagents:[]});setResult(null);setError("");}}>Use full library</button>}
      <ChemicalLibrary build={()=>build("library")} built={built?.slot==="library"?built:null} actions={entry=><div className="libraryActions">
        {entry.rules.map(id=><button type="button" key={id} disabled={form.reagents?.includes(id)}
          onClick={()=>change("reagents",[...(form.reagents??[]),id])}>Use {catalog.find(g=>g.id===id).reagent}</button>)}
        {entry.donor && <button type="button" onClick={()=>{setForm({...form,reagents:form.reagents??[],libraryReagents:[...(form.libraryReagents??[]).filter(r=>r.smiles!==entry.smiles),{name:entry.name,smiles:entry.smiles}]});setResult(null);setError("");}}>Use as substitution reagent</button>}
        {entry.smiles && [["reactant","Starting material"],["target","Target product"],["partner","Coupling partner"]].map(([key,label])=>
          <button type="button" key={key} onClick={()=>change(key,entry.smiles,true)}>Use as {label.toLowerCase()}</button>)}
      </div>}/></div></div>
  </fieldset></form>
    {!!result?.steps.length && <>
      <ResultHeader title={<>{result.steps.length}-step route to <MoleculeName structure={result.steps.at(-1).product}/></>} action="Plan new synthesis" onEdit={()=>setResult(null)}/>
      {result.message && <p role="status">{result.message}</p>}
      <SequenceAnimation steps={result.steps} MechanismViewer={MechanismViewer}/></>}
  </div></div></>;
}
