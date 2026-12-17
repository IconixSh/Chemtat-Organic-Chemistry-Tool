"use client";
import {MoleculeInput,MoleculeName,MoleculeNames,rememberNames,resolveName} from "./molecule-name";
import {Fragment,useEffect,useId,useMemo,useRef,useState} from "react";
import FullscreenButton from "./fullscreen-button";
import {LiveDrawing} from "./structure-drawing";
import ResultHeader from "./result-header";
import ConditionPicker,{SelectedReagent,conditionSummary,libraryReagent} from "./condition-picker";
import catalog from "./reaction-catalog";
import namedReactions from "../named_reactions.json";
import ChemicalLibrary,{SearchLanding} from "./chemical-library";
import {elementColor} from "./element-colors";
import RouteAtoms,{MoleculeStrip,stageCompounds,routeCharge,transferFrame} from "./route-atoms";
import {Glyph,StudioRail,Tool} from "./studio";
import {ChemicalLink,chemicalText,sceneReferences} from "./chemical-references";

async function post(path,body,signal){
  const response=await fetch(path,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(body),signal});
  const result=await response.json();
  if(!response.ok)throw Error(result.error||"The server could not complete the request.");
  if(result.knownNames)rememberNames(Object.entries(result.knownNames));
  return result;
}

function BondAnimation({step,steps,replaceStep,initialStage=0,showBackgroundLink,autoPlay=false}){
  const sequence=!!steps;
  const command=useRef(null);
  const [layers,setLayers]=useState({labels:true,layers:true,panel:true,grid:true});
  const toggle=name=>setLayers(v=>({...v,[name]:!v[name]}));
  const [projection,setProjection]=useState(false);
  const [t,seek]=useState(initialStage*100),[playing,play]=useState(autoPlay);
  const [held,hold]=useState(false);
  const [reason,setReason]=useState(null);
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
  const compounds=useMemo(()=>stageCompounds(model),[model]);
  const f=t/100-stageNumber,{start,end,symbols,before,after}=model;
  const frame=model.motion?.[Math.round(f*100)];
  const positions=frame?.xyz??transferFrame(model,f)??start.map((a,i)=>{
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
  useEffect(()=>{
    if(reason===reaction && layers.panel){
      document.getElementById(reasonId)?.scrollIntoView({block:"nearest",inline:"nearest"});
    }
  },[reason,reaction,layers.panel,reasonId]);
  const refs=useMemo(()=>sceneReferences(model,reaction.reagentRoles),[model,reaction.reagentRoles]);
  const [selection,setSelection]=useState(null);
  const selected=selection?.model===model?selection:null;
  function highlight(target){
    play(false);
    if(selected?.atoms===target.atoms && selected.term===target.term){setSelection(null);return;}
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
  const notes=<>
    {sequence && <>{count>1 ?
      <label className="mechanismStage">Mechanism stage {stageNumber+1} of {count}
        <select aria-label="Mechanism stage" value={stageNumber} onChange={e=>jump(Number(e.target.value))}>
          {step.stages.map((s,i)=><option key={i} value={i}>{s.shortLabel} · {s.label.replace(/^Step \d+ · /,"")}</option>)}
        </select>
      </label>:<h3>{stage.label}</h3>}
      <div className="activeProduct" aria-live="polite" aria-atomic="true">
        {model.productLabel && !model.productStructure?
          <><span>At the end of this stage</span><strong>{model.productLabel}</strong></>:
        model.productStructure && model.productStructure!==reaction.product?
          <><span>At the end of this stage</span><strong><MoleculeName structure={model.productStructure} fallback={model.productLabel||"Intermediate"}/></strong></>:
          <><span>Step {stage.number} product · {reaction.evidence??(reaction.publication?"Reported":"Predicted")}</span>
          <strong><MoleculeName structure={reaction.product} fallback={reaction.productFormula}/></strong></>}
      </div>
      </>}
    <strong>{linked(stage?.reagent??step.reagent)}</strong>
    {reaction.motionWarning && <p role="status">{reaction.motionWarning}</p>}
    {frame && <p className="routeMotionNote">{linked(frame.note)}</p>}
    {frame?.partialCharges && Object.keys(frame.partialCharges).length>0 && <small>δ+ and δ− indicate partial charges as bonds change.</small>}
    {(!frame || stage.action) && <p>{linked(stage?.action??model.action??step.rationale)}</p>}
    {model.electronChange!=null && <p className="electronBalance">{Math.abs(model.electronChange)} e⁻ {model.electronChange>0?"accepted":"released"} in this half-reaction.</p>}
    {(Object.keys(model.radicalsBefore??{}).length>0 || Object.keys(model.radicalsAfter??{}).length>0) && <small>• marks an unpaired electron.</small>}
    {sequence && <small>Green bonds form. Rust bonds break.</small>}
    {selected && <p className="highlightStatus" role="status">{selected.caption??("Highlighted · "+selected.term)}</p>}
    {sequence && <details className="reagentReason" id={reasonId} open={reason===reaction}>
      <summary onClick={e=>{e.preventDefault();setReason(reason===reaction?null:reaction);}}>Why this reagent?</summary>
      {reaction.preference && reaction.preference!=="Introductory textbook choice" && <strong>{reaction.preference}</strong>}
      <p>{linked(reaction.rationale)} {linked(reaction.selectionReason)}{showBackgroundLink && reaction.reference && <> <a href={reaction.reference}>Reaction background</a></>}</p>
    </details>}
    {sequence && <StepDetails key={stage.number} step={reaction} linked={linked} pause={()=>play(false)}
      useAlternative={async (item,signal)=>{
        const first=step.stages.findIndex(s=>s.number===stage.number);
        await replaceStep(stage.number-1,item,signal);
        if(signal.aborted)return;
        jump(first);setProjection(false);setSelection(null);setReason(null);
        panel.current?.querySelector(".stageNotes")?.scrollTo(0,0);
      }}/>}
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
  return <div className={"routeAnimation"+(enlarged?" enlarged":"")+(sequence?" studioSequence":"")} ref={panel}>
    {sequence && !enlarged && <RouteLine steps={steps} current={stage.number-1} onSelect={selectStep} reasonId={reasonId}/>}
    <div className="routeAnimTools">
    {sequence && <b className="stageCounter">Step {stage.number} / {steps.length}</b>}
    <MoleculeStrip compounds={compounds} selected={selected} highlight={highlight}/>
    {reaction.mechanism && <b className="stageCounter">{reaction.mechanism}</b>}
    </div>
    <div className="reactionStage" data-grid={layers.grid} data-labels={layers.labels} data-panel={layers.panel}>
    {sequence && <StudioRail {...{command,projection,layers,toggle}}/>}
    <FullscreenButton expanded={enlarged} onClick={toggleFullscreen}/>
    {!projection && <RouteAtoms pan={!!layers.pan} onUnavailable={setProjection} command={command} halosVisible={layers.layers} model={model} compounds={compounds} fraction={f} selection={selected}>{notes}</RouteAtoms>}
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
          const order=frame?.orders[id];
          const weight=order==null?old*(1-f)+next*f:Math.min(1,Math.max(0,order-i));
          const offset=i*4,dx=(v-y)*offset/len,dy=(x-u)*offset/len;
          return <line key={i} x1={x+dx} y1={y+dy} x2={u+dx} y2={v+dy}
            stroke={old===next?"#546560":next>old?"#167762":"#b55735"} strokeWidth="2.8"
            strokeDasharray={old!==next && weight>0 && weight<1?"6 3":undefined} opacity={weight}/>;
        })}</g>;
      })}
      {pts.map(([x,y],i)=><g key={i} opacity={!start[i]?(end[i]?f:0):!end[i]?1-f:1}>
        {selected?.atoms.includes(i) && <circle cx={x} cy={y} r="11" fill="none" stroke="#6749a9" strokeWidth="2.5"/>}
        <circle cx={x} cy={y} r="8" fill={elementColor(symbols[i])}/><text x={x} y={y+4} textAnchor="middle" fontSize="11" fill={symbols[i]==="H"?"var(--ink)":"white"}>{symbols[i]}</text>
        <text x={x} y={y-9} textAnchor="middle" className="chargeSign">{routeCharge(model,i,f)}</text></g>)}
      {model.annotations?.map(n=> (start[n.atom] || end[n.atom]) && <text key={n.atom} x={pts[n.atom][0]+8} y={pts[n.atom][1]-10} className="transferLabel">{n.label}</text>)}
    </svg>}
    <div className="timeline">
      {sequence && count>1 && <div className="currentStage" role="status" title={stage.label}>
        <strong>{stage.shortLabel}</strong> {sequence?stage.label.replace(/^Step \d+ · /,"")+" · ":""}{stage.reagent}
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
  const structure=(index,src,formula,smiles,product=false)=>{
    const label="Step "+(index+1)+(product?" product":" input")+" · "+formula;
    const namedProduct=product && !!onSelect;
    return <Cell className="lineCompound" aria-label={namedProduct?undefined:label}
      data-product={namedProduct || undefined} data-active={namedProduct && current===index || undefined}
      onClick={onSelect && (()=>onSelect(index,product?"product":"input"))}>
      {namedProduct && <span className="productStep">Step {index+1} product</span>}
      <img src={src} alt={namedProduct?"":product?"Product structure":"Input structure"}/>
      {namedProduct && <strong className="productName"><MoleculeName structure={smiles} fallback=""/></strong>}
      <span>{formula}</span>
      {!namedProduct && smiles && <span className="compoundHover" role="tooltip"><MoleculeName structure={smiles} fallback={formula}/></span>}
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
          {structure(i,src,step.inputFormulas[j],step.inputSmiles[j])}
        </Fragment>)}
        <Cell className="lineArrow" aria-current={current===i?"step":undefined} aria-controls={reasonId}
          title={onSelect?"View step "+(i+1)+" and explain this reagent":step.reagent}
          onClick={onSelect && (()=>onSelect(i,"arrow"))}>
          <span><small>{step.suggested?"Suggested step":"Step"} {i+1}</small><strong>{step.reagentFormula}</strong></span>
          <i aria-hidden="true"/><small>{step.reagent}</small>
        </Cell>
        {structure(i,step.image,step.productFormula,step.product,true)}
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
  if(!result.steps.length)return <p role="status">No animation is available for this entry.</p>;
  return <SequenceAnimation steps={result.steps} autoPlay/>;
}

function AlternativeReagents({items,pause,useAlternative}){
  const [selected,select]=useState(null);
  const [busy,setBusy]=useState(false),[error,setError]=useState("");
  const request=useRef(null);
  useEffect(()=>()=>request.current?.abort(),[]);
  function close(){
    request.current?.abort();setBusy(false);setError("");select(null);
  }
  async function apply(){
    const controller=new AbortController();
    request.current=controller;
    setBusy(true);setError("");
    try{
      await useAlternative(selected,controller.signal);
      if(!controller.signal.aborted)close();
    }catch(err){
      if(!controller.signal.aborted){setError(err.message);setBusy(false);}
    }
  }
  const dialog=useRef(null),title=useId();
  useEffect(()=>{
    if(!selected)return;
    const node=dialog.current;
    node.showModal();
    return ()=>node.close();
  },[selected]);
  if(!items.length)return null;
  return <details className="alternativeList">
    <summary>Alternative reagents</summary>
    <ul>{items.map(item=><li key={item.reagent}>
      <button type="button" aria-haspopup="dialog" onClick={()=>{pause();select(item);}}>{item.reagent}<Glyph name="open"/></button>
    </li>)}</ul>
    {selected && <dialog className="alternativeInfo" ref={dialog} aria-labelledby={title}
      onCancel={e=>{e.preventDefault();e.stopPropagation();close();}}
      onKeyDown={e=>{if(e.key==="Escape")e.stopPropagation();}}
      onClick={e=>{if(e.target===e.currentTarget)close();}}>
      <div>
        <div className="alternativeHeading"><h2 id={title}>{selected.reagent}</h2>
          <button type="button" aria-label="Close reagent details" onClick={close}>×</button>
        </div>
        <h4>Chemical role</h4><p>{selected.rationale}</p>
        <div className="alternativeParts">{selected.components.map((part,i)=><div key={i}>
          {part.image && <img src={part.image} alt={part.name+" structure"}/>}
          <strong>{part.name}</strong>
          {part.name!==part.formula && <span>{part.formula}</span>}
          {part.role && <small>{part.role}</small>}
        </div>)}</div>
        {!selected.components.some(part=>part.image) && <p>This condition has no single molecular structure in the library.</p>}
        {error && <p role="alert">{error}</p>}
        <button type="button" className="applyAlternative" disabled={busy} onClick={apply}>{busy?"Preparing 3D animation…":"Use this reagent"}</button>
      </div>
    </dialog>}
  </details>;
}

function StepDetails({step,linked,pause,useAlternative}){
  return <>
    {step.publication && <a href={step.publication}>Open source record</a>}
    {step.worksheetTopics?.map(topic=><details key={topic.name}><summary>{topic.name}</summary><p>{linked(topic.explanation)}</p></details>)}
    {step.alternatives && <AlternativeReagents items={step.alternatives} pause={pause} useAlternative={useAlternative}/>}
    {!!step.competingProducts?.length && <details><summary>Major and minor products</summary>
      <div className="productComparison">{step.competingProducts.map(p=>
        <details key={p.smiles} open={p.productRank==="Predicted major"}>
          <summary>{p.productRank}{p.smiles===step.product?" · selected route":""}<img className="productThumb" src={p.image} alt="Competing alkene structure"/></summary>
          <img src={p.image} alt="Competing alkene structure"/><p>{p.rankReason}</p>
        </details>)}</div>
    </details>}
  </>;
}

function SequenceAnimation({steps,replaceStep,startAt=0,showBackgroundLink=false,autoPlay=false}){
  useEffect(()=>{
    // Visible molecules queue first. Warm later intermediates before scrubbing.
    for(const step of steps){
      for(const phase of step.stages?.length?step.stages:[{model:step.animation}]){
        if(!phase.model)continue;
        for(const {structure} of stageCompounds(phase.model))if(structure)resolveName(structure);
      }
    }
  },[steps]);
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
    <BondAnimation steps={steps} step={{stages}} replaceStep={replaceStep} showBackgroundLink={showBackgroundLink} autoPlay={autoPlay}
      initialStage={Math.max(0,stages.findIndex(s=>s.number===startAt+1))}/>
  </section>;
}

function StepHandle({index,onMove}){
  const drag=useRef(null);
  function start(e){
    if(!e.isPrimary || e.button!==0)return;
    const handle=e.currentTarget,row=handle.parentElement;
    const rows=Array.from(row.parentElement.children);
    const boxes=rows.map(el=>el.getBoundingClientRect());
    handle.setPointerCapture(e.pointerId);
    row.classList.add("movingStep");
    drag.current={rows,boxes,start:e.clientY+window.scrollY,y:e.clientY,to:index};
    update();
  }
  function update(){
    const state=drag.current;
    if(!state)return;
    const {boxes,rows,y,start}=state;
    const speed=y<42?-10:y>window.innerHeight-42?10:0;
    if(speed)window.scrollBy(0,speed);
    const dy=y+window.scrollY-start;
    const gap=boxes[1].top-boxes[0].bottom;
    const offset=boxes[index].height+gap;
    let to=index;
    // Cross the midpoint of a neighbouring row, even when its editor is tall.
    while(to<rows.length-1 && boxes[index].bottom+dy>boxes[to+1].top+boxes[to+1].height/2)to++;
    while(to>0 && boxes[index].top+dy<boxes[to-1].top+boxes[to-1].height/2)to--;
    state.to=to;
    rows.forEach((el,i)=>{
      const shift=i===index?dy:i>index && i<=to?-offset:i<index && i>=to?offset:0;
      el.style.transform="translateY("+shift+"px)";
    });
    state.frame=requestAnimationFrame(update);
  }
  function finish(commit){
    const state=drag.current;
    if(!state)return;
    cancelAnimationFrame(state.frame);
    drag.current=null;
    for(const row of state.rows){
      row.style.transform="";
      row.classList.remove("movingStep");
    }
    if(commit)onMove(index,state.to);
  }
  useEffect(()=>()=>finish(false),[]);
  return <button type="button" className="stepHandle" aria-label={"Reorder step "+(index+1)}
    title="Drag up or down, or use the arrow keys"
    onPointerDown={start} onPointerMove={e=>{if(drag.current)drag.current.y=e.clientY;}}
    onPointerUp={e=>{
      if(!drag.current)return;
      cancelAnimationFrame(drag.current.frame);
      drag.current.y=e.clientY;
      update();
      finish(true);
    }} onLostPointerCapture={()=>finish(false)}
    onKeyDown={e=>{
      if(e.key==="Escape")finish(false);
      if(!drag.current && ["ArrowUp","ArrowDown"].includes(e.key)){
        e.preventDefault();onMove(index,index+(e.key==="ArrowUp"?-1:1));
      }
    }}>
    <svg width="16" height="22" viewBox="0 0 16 22" aria-hidden="true" fill="currentColor">
      {[4,11,18].map(y=><g key={y}><circle cx="5" cy={y} r="1.7"/><circle cx="11" cy={y} r="1.7"/></g>)}
    </svg>
  </button>;
}

function SchemeInput(props){
  return <div className="schemeMaterial">
    <MoleculeInput {...props}/>
    <LiveDrawing label={props.label} value={props.value} immediate={props.generated}/>
  </div>;
}

function StepLibrary({group,step,onAdd,dragProps,panel}){
  const [message,notify]=useState("");
  function add(item){
    if(!item)return notify("No supported reagent condition. Drag a structure to a molecule field instead.");
    if(group.conditions.includes(item.id))return notify(item.name+" is already in this step.");
    onAdd(item.id);
    panel.current.open=false;
  }
  return <SchemeLibrary panel={panel} label={`Chemical library for step ${step}`}
    guide="Click to add a reagent or drag to either molecule." message={message} notify={notify}>
      <ChemicalLibrary placement={{
        dragProps,cancel:()=>notify(""),select:entry=>add(libraryReagent(entry)),
        hint:entry=>{
          const item=libraryReagent(entry);
          return item?"Add · "+item.name:entry.smiles?"Drag to a molecule field":"Reference only";
        }
      }} actions={entry=><div className="libraryActions">
        {catalog.filter(c=>entry.rules.includes(c.id) && c.id!==libraryReagent(entry)?.id).map(c=>
          <button key={c.id} type="button" onClick={()=>add({id:c.id,name:c.reagent})}>{c.reagent}</button>)}
      </div>}/>
  </SchemeLibrary>;
}

function SchemeLibrary({panel,label,guide,message,notify,children}){
  return <details className="conversionLibrary" ref={panel}
    onToggle={e=>{
      notify("");
      if(e.currentTarget.open)e.currentTarget.querySelector("input[type=search]")?.focus();
    }}
    onKeyDown={e=>{
      if(e.key==="Enter" && e.target.tagName==="INPUT")e.preventDefault();
      if(e.key==="Escape"){panel.current.open=false;panel.current.querySelector("summary").focus();}
    }}>
    <summary>{label}</summary>
    <div className="conversionSearch">
      <small>{guide}</small>
      {message && <p role="status">{message}</p>}
      {children}
    </div>
  </details>;
}

function ForwardReaction({built,build}){
  const [form,setForm]=useState({reactant:"",partner:"",groups:[{id:0,conditions:[]}]});
  const [result,show]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  const nextGroup=useRef(1);
  const [editing,editStep]=useState(0);
  const panel=useRef(null);
  const activeIndex=form.groups.findIndex(g=>g.id===editing);
  const [dragged,setDragged]=useState(null),[over,setOver]=useState(null);
  const [names,setNames]=useState({});
  function clearDrag(){setDragged(null);setOver(null);}
  function dragProps(entry){
    return {draggable:!!entry.smiles,onDragStart(e){
      e.dataTransfer.setData("application/x-chemtat-compound",entry.name);
      e.dataTransfer.effectAllowed="copy";
      setDragged(entry);
    },onDragEnd:clearDrag};
  }
  function dropField(key){
    return {
      "data-destination":over===key?"over":dragged?"ready":"idle",
      onDragOver(e){
        if(!dragged)return;
        e.preventDefault();e.dataTransfer.dropEffect="copy";setOver(key);
      },
      onDragLeave(e){if(!e.currentTarget.contains(e.relatedTarget))setOver(null);},
      onDrop(e){
        if(!dragged)return;
        e.preventDefault();clearDrag();
        if(panel.current)panel.current.open=false;
        if(dragged.smiles.length>160)return setError("This molecule exceeds the 160-character structure limit.");
        setNames(prev=>({...prev,[dragged.smiles]:dragged.name}));
        change(key,dragged.smiles,true);
      }
    };
  }
  function moveStep(from,to){
    if(from===to || to<0 || to>=form.groups.length)return;
    const groups=[...form.groups];
    const [group]=groups.splice(from,1);
    groups.splice(to,0,group);
    change("groups",groups);
  }
  function addStep(){
    const id=nextGroup.current++;
    change("groups",[...form.groups,{id,conditions:[]}]);
    editStep(id);
  }
  function removeStep(index){
    const groups=form.groups.filter((_,i)=>i!==index);
    change("groups",groups);
    editStep(groups[Math.min(index,groups.length-1)].id);
  }
  const [outcome,setOutcome]=useState(0);
  const product=result?.outcomes[outcome];
  const steps=[...(result?.stages??[]),...(product?[product]:[])];
  function change(key,value,generated=false){
    setForm(prev=>({...prev,[key]:value,generated:{...prev.generated,[key]:generated}}));
    show(null);setError("");
  }
  useEffect(()=>{
    if(built?.slot==="prepare"){show(null);setError("");}
  },[built]);
  async function predict(picks={}){
    setBusy(true);setError("");show(null);setOutcome(0);
    try{const response=await post("/api/plan",{...form,groups:form.groups.map(g=>g.conditions),picks,mode:"forward"});show({...response,picks});}
    catch(e){setError(e.message);}
    finally{setBusy(false);}
  }
  function continueReaction(){
    if(result.branchStep!=null){predict({...result.picks,[result.branchStep]:outcome});return;}
    const id=nextGroup.current++;
    editStep(id);
    setForm({reactant:product.product,partner:"",groups:[{id,conditions:[]}],generated:{reactant:true}});
    show(null);
  }
  return <div className="routePlanner" aria-busy={busy}>
  <form hidden={steps.length>0} onSubmit={e=>{e.preventDefault();predict();}}><fieldset disabled={busy}>
    <div className="reactionEntry">
    <div className="reactionInputs">
    {[["reactant","Starting material"],["partner","Second molecule (optional)"]].map(([key,label])=>
      <SchemeInput key={key} label={label} fieldProps={dropField(key)} displayName={names[form[key]]} onBuild={build} onPlace={smiles=>change(key,smiles,true)} required={key==="reactant"} maxLength={160} placeholder="IUPAC name or SMILES"
        generated={form.generated?.[key]} value={form[key]} onChange={e=>change(key,e.target.value)}/>)}
    </div>
    <div className="reactionMiddle">
    <div className="reagentGroups" role="list" aria-label="Reaction steps">
    {form.groups.map((group,index)=><div className="stepRow" role="listitem" key={group.id}>
      {form.groups.length>1 && <StepHandle index={index} onMove={moveStep}/>}
      {group.id!==editing?
      <div className="stepSummary">
        <span>{conditionSummary(group.conditions)}</span>
        <button type="button" onClick={()=>editStep(group.id)}>Edit step {index+1}</button>
      </div>:<fieldset className="reagentGroup">
      <legend>Step {index+1}</legend>
      <button type="button" className="primary stepDone" onClick={()=>editStep(null)}>Done</button>
      <ConditionPicker autoFocus={form.groups.length>1} value={group.conditions} onChange={value=>change("groups",form.groups.map((g,i)=>i===index?{...g,conditions:value}:g))}/>
      {form.groups.length>1 && <button type="button" onClick={()=>removeStep(index)}>Remove step {index+1}</button>}
    </fieldset>}</div>)}
    </div>
    <div className="reactionDirection" aria-hidden="true"/>
    </div>
    <div className="unknownProduct schemeUnknown" role="img" aria-label="Product to predict"><span>?</span>Product</div>
    </div>
    {activeIndex>=0 && <StepLibrary key={editing} panel={panel} step={activeIndex+1}
      group={form.groups[activeIndex]} dragProps={dragProps}
      onAdd={id=>change("groups",form.groups.map(g=>g.id===editing?{...g,conditions:[...g.conditions,id]}:g))}/>}
    <div className="stepActions">
      <p>Reagents in one step act together. Each new step starts with the previous product.</p>
      <button type="button" onClick={addStep}>Add next step</button>
      <button className="primary">{busy?"Predicting…":"Predict products"}</button>
    </div>
    {error && <p role="alert">{error}</p>}
    {!steps.length && result?.message && <p role="status">{result.message}</p>}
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
    <SequenceAnimation key={outcome} steps={steps} showBackgroundLink/>
  </>}
  </div>;
}

const synthesisTabs=[["planner","Organic Conversions"],["forward","Make a reaction"]];

// A single library compound can support several routes, including direct substitution.
const methodKey="chemtat.checked-methods.v1";
function readMethods(){
  try{
    const entries=JSON.parse(localStorage.getItem(methodKey)??"[]");
    return Array.isArray(entries)?entries.slice(0,50).filter(recipe=>Array.isArray(recipe) && recipe.length>0 && recipe.length<=12 &&
      recipe.every(step=>step && ["start","end","group","reagent"].every(key=>typeof step[key]==="string"))):[];
  }catch{return [];}
}

function storeMethod(recipe,save){
  try{
    const key=JSON.stringify(recipe);
    const entries=readMethods().filter(item=>JSON.stringify(item)!==key);
    if(save)entries.unshift(recipe);
    localStorage.setItem(methodKey,JSON.stringify(entries.slice(0,50)));
    return save?"saved":"removed";
  }catch{return "failed";}
}

function SavedMethods(){
  const [methods,refresh]=useState([]);
  const [open,setOpen]=useState(false);
  useEffect(()=>refresh(readMethods()),[]);
  const [error,setError]=useState(false);
  if(!methods.length)return null;
  return <details className="savedMethods" onToggle={e=>setOpen(e.currentTarget.open)}>
    <summary>Saved methods on this browser ({methods.length})</summary>
    {open && methods.map((steps,i)=><div className="methodMemory" key={i}>
      <span><MoleculeName structure={steps[0].start}/> → <MoleculeName structure={steps.at(-1).end}/>
        <small>{steps.map(step=>step.reagent).join(" → ")}</small></span>
      <button type="button" onClick={()=>{
        setError(storeMethod(steps,false)==="failed");
        refresh(readMethods());
      }}>Forget method</button>
    </div>)}
    {error && <p role="alert">Could not update browser storage.</p>}
  </details>;
}

function plannerRequest({choices=[],...fields}){
  if(!choices.length)return fields;
  return {...fields,reagents:[...new Set(choices.flatMap(c=>c.rules))],
    libraryReagents:choices.filter(c=>c.donor).map(({name,smiles})=>({name,smiles}))};
}

export function NamedReactions({onPlan}){
  const [topic,chooseTopic]=useState(""),[filter,filterTopics]=useState("");
  const query=filter.trim().toLowerCase();
  const matches=query?namedReactions.filter(r=>r.name.toLowerCase().includes(query))
    .sort((a,b)=>a.name.localeCompare(b.name)):[];
  const selected=namedReactions.find(r=>r.name===topic);
  return <>
  {!selected && <div className="workspaceTitle"><h1>Named reactions</h1></div>}
  {!selected?<SearchLanding>
    <div className="chemicalFields" data-idle={!query}>
      <div className="moleculeField">
        <label htmlFor="reaction-query">Search by reaction name</label>
        <input id="reaction-query" type="search" value={filter} onChange={e=>filterTopics(e.target.value)}
          onKeyDown={e=>{if(e.key==="Enter" && !e.nativeEvent.isComposing && matches.length)chooseTopic(matches[0].name);}}
          placeholder="e.g. Grignard, Aldol addition, Williamson ether synthesis"/>
      </div>
    </div>
    {query && (matches.length?<div className="chemicalResults reactionMatches" aria-label="Matching reactions">
      {matches.map(r=><button key={r.name} type="button" onClick={()=>chooseTopic(r.name)}>{r.name}</button>)}
    </div>:<p role="status">No matching reactions.</p>)}
  </SearchLanding>:<section id="named-panel">
      <ResultHeader title={selected.name} action="Search another reaction" onEdit={()=>chooseTopic("")}>
      {selected.start && <button type="button" onClick={()=>onPlan(selected)}>Use in synthesis planner</button>}</ResultHeader>
      <p>{selected.explanation}</p>
      <NamedScheme key={selected.name} name={selected.name}/>
  </section>}</>;
}

function MethodEditor({form,start,goal,fromRoutes,onBack}){
  const [attempt,showAttempt]=useState(false);
  const [groups,setGroups]=useState([{conditions:[],partner:form.partner||"",id:0}]);
  const [editing,edit]=useState(0), nextId=useRef(1);
  const [result,setResult]=useState(null),[busy,setBusy]=useState(false),[error,setError]=useState("");
  const pending=useRef(null);
  useEffect(()=>()=>pending.current?.abort(),[]);
  function update(index,patch){
    setGroups(groups.map((group,i)=>i===index?{...group,...patch}:group));
    setError("");
  }
  async function check(picks={}){
    const controller=new AbortController();
    pending.current=controller;
    setBusy(true);setError("");showAttempt(false);
    try{
      const response=await post("/api/plan",{...plannerRequest(form),mode:"check-method",savedMethods:readMethods(),
        groups:groups.map(g=>g.conditions),partners:groups.map(g=>g.partner),picks},controller.signal);
      if(controller.signal.aborted)return;
      const memory=response.verdict==="match" && !response.knownMethod && response.recipe?.length?storeMethod(response.recipe,true):null;
      setResult({...response,picks,memory});
    }catch(e){if(!controller.signal.aborted)setError(e.message);}
    finally{if(!controller.signal.aborted)setBusy(false);}
  }
  const steps=result && [...result.stages,...(result.branchStep==null?result.outcomes:[])];
  const keep=result?.keepSteps;
  const suggested=result?.suggestedSteps;
  const guided=!!keep && !attempt;
  const displayed=guided?[...steps.slice(0,keep),...suggested.map(s=>({...s,suggested:true}))]:steps;
  const firstStep=guided?Math.min(keep,displayed.length-1):0;
  const titles={match:"Correct! Your method reaches the target.",different:"Your method did not reach the target",unsupported:"Your method could not be completed",choose:"Choose a product"};
  const failed=result && ["different","unsupported"].includes(result.verdict);
  const correction=result?.correction;
  function applyCorrection(){
    const {index,additions}=correction;
    update(index,{conditions:[...groups[index].conditions,...additions]});
    edit(index);
    setResult(null);
  }
  return <>
    <ResultHeader title={result?titles[result.verdict]:"Check your method"} action={fromRoutes?"Back to routes":"Back to conversion"} onEdit={onBack}>
      {keep && <>
        <button type="button" onClick={()=>showAttempt(!attempt)}>{attempt?"Show suggested route":"Show my attempt"}</button>
      </>}
      {result && <button type="button" onClick={()=>{edit(result.branchStep??Math.min(result.stages.length,groups.length-1));setResult(null);}}>Edit method</button>}
    </ResultHeader>
    {!result?<form className="methodEditor" onSubmit={e=>{e.preventDefault();check();}}>
      <fieldset disabled={busy}>
        <div className="methodGoal">{[start,goal].map((s,i)=>
          <div key={i}><small>{i?"Target product":"Starting material"}</small>
            <LiveDrawing value={s} label={i?"Target":"Start"} immediate/><MoleculeName structure={s}/></div>)}</div>
        <p>Choose the reagents for each step in order. Reagents in the same step act together. Only new, correct methods are saved in this browser.</p>
        <div className="reactionMiddle">
          {groups.map((group,i)=><div key={group.id} className="methodRow">
            <b>Step {i+1}</b>
            {editing===i?<div>
              <ConditionPicker autoFocus={i>0} value={group.conditions} onChange={conditions=>update(i,{conditions})}/>
              <label>Second molecule (optional)<input maxLength={160} placeholder="Name or SMILES" value={group.partner}
                onChange={e=>update(i,{partner:e.target.value})}/></label>
            </div>:<span>{[conditionSummary(group.conditions),group.partner].filter(Boolean).join(" · ")}</span>}
            <div><button type="button" onClick={()=>edit(editing===i?null:i)}>{editing===i?"Done":"Edit"}</button>
            {groups.length>1 && <button type="button" aria-label={"Remove step "+(i+1)} onClick={()=>{
              setGroups(groups.filter((_,n)=>i!==n));edit(Math.max(0,i-1));setError("");
            }}>×</button>}</div>
          </div>)}
        </div>
        {error && <p role="alert">{error}</p>}
        <div className="methodActions">
          <button type="button" disabled={groups.length>=12} onClick={()=>{
            edit(groups.length);setGroups([...groups,{conditions:[],partner:"",id:nextId.current++}]);
          }}>Add next step</button>
          <button className="primary">{busy?"Checking…":"Check method"}</button>
        </div>
      </fieldset>
    </form>:<>
      {!result.knownMethod && <div className="methodFeedback" data-verdict={result.verdict} role="status">
        {correction?<div className="methodCorrection">
          <div><strong>{correction.title}</strong><p>{correction.why}</p></div>
          <button type="button" onClick={applyCorrection}>Add to step {correction.index+1}</button>
        </div>:failed && <strong>{result.verdict==="different"?"Wrong product.":result.message.split(" This does not rule out")[0]} </strong>}
        {result.verdict==="choose" && result.message}
        {result.hint} Target <b><MoleculeName structure={goal}/></b>
        {result.memory && <div className="methodMemory">
          {result.memory==="saved"?"Saved in this browser. Chemtat will recheck these steps for future conversions.":result.memory==="removed"?"Removed from this browser.":"Browser storage unavailable. Your result is unchanged."}
          {result.memory!=="failed" && <button type="button" onClick={()=>setResult({...result,memory:storeMethod(result.recipe,result.memory!=="saved")})}>
            {result.memory==="saved"?"Forget method":"Save method"}
          </button>}
        </div>}
        {!!steps.length && result.verdict!=="match" && <> · {result.verdict==="different"?"Predicted product":"Product so far"} <b><MoleculeName structure={steps.at(-1).product}/></b></>}
        {keep && <div className="methodGuide">
          <b>{guided?"Suggested correction":"Your attempt"}</b> · {suggested.length===0?
            "Stop after step "+keep+". You already reached the target.":
            <>Keep {keep===1?"step 1":"steps 1 to "+keep}. Continue from <b><MoleculeName structure={steps[keep-1].product}/></b>.</>}
        </div>}
      </div>}
      {result.branchStep!=null && <div className="methodBranches">{result.outcomes.map((step,i)=>
        <button type="button" key={i} disabled={busy} onClick={()=>check({...result.picks,[result.branchStep]:i})}>
          <img src={step.image} alt={step.productFormula}/><MoleculeName structure={step.product}/><small>{step.reagent}</small>
        </button>)}</div>}
      {!!displayed.length && <SequenceAnimation key={displayed.length+"-"+guided} steps={displayed} startAt={firstStep}/>}
      {error && <p role="alert">{error}</p>}
    </>}
  </>;
}

export default function RoutePlanner({built,build}){
  const [tab,setTab]=useState("planner");
  const [form,setForm]=useState({reactant:"",target:"ethanoic acid",partner:"",depth:6});
  const [routeIndex,selectRoute]=useState(0),[checking,setChecking]=useState(false);
  const choices=form.choices??[];
  const library=useRef(null);
  function openLibrary(){
    library.current.open=true;
    library.current.querySelector("input[type=search]")?.focus();
  }
  const [libraryNames,setLibraryNames]=useState(()=>new Map());
  const [dragged,setDragged]=useState(null),[over,setOver]=useState(null);
  const [message,notify]=useState("");
  function cancelPlacement(){
    setDragged(null);setOver(null);
  }
  function place(key,entry){
    if(!entry || busy)return;
    cancelPlacement();
    if(key!=="choices"){
      library.current.open=false;
      if(!entry.smiles || entry.smiles.length>160)return setError("Choose a molecule with a supported structure for this field.");
      setLibraryNames(names=>new Map(names).set(entry.smiles,entry.name));
      change(key,entry.smiles,true);
      return;
    }
    if(!entry.rules.length && !entry.donor)return notify(entry.name+" has no supported reagent role in this planner.");
    if(choices.some(c=>c.name===entry.name || (entry.smiles && c.smiles===entry.smiles)))return notify(entry.name+" is already selected.");
    if(entry.donor && choices.filter(c=>c.donor).length>=20)return notify("The planner supports up to 20 substitution reagents.");
    change("choices",[...choices,entry]);
    library.current.open=false;
  }
  const placement={
    selected:dragged,
    select:entry=>place("choices",entry),
    hint:entry=>entry.rules.length || entry.donor?"Add reagent":entry.smiles?"Drag to a molecule field":"Reference only",
    cancel:()=>notify(""),
    dragProps:entry=>({
      draggable:!!entry.smiles,
      onDragStart(e){
        setDragged(entry);
        e.dataTransfer.setData("application/x-chemtat-compound",entry.name);
        e.dataTransfer.effectAllowed="copy";
      },
      onDragEnd:cancelPlacement
    })
  };
  function destination(key){
    return {
      "data-destination":over===key?"over":dragged?"ready":"idle",
      onDragOver(e){
        if(!dragged)return;
        e.preventDefault();e.dataTransfer.dropEffect="copy";setOver(key);
      },
      onDragLeave(e){if(!e.currentTarget.contains(e.relatedTarget))setOver(null);},
      onDrop(e){if(dragged){e.preventDefault();place(key,dragged);}}
    };
  }
  const [result,setResult]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  useEffect(()=>{
    if(!built)return;
    setChecking(false);
    if(built.slot==="named"){
      const selected=built.reaction;
      cancelPlacement();
      setForm({generated:{reactant:true,target:true},reactant:selected.start,target:selected.target,partner:"",depth:selected.ids.length,
        choices:selected.ids.map(id=>({name:catalog.find(g=>g.id===id)?.reagent??id,rules:[id]}))});
      setResult(null);setError("");setTab("planner");
    }else if(built.slot==="prepare"){
      cancelPlacement();setResult(null);setError("");
    }
  },[built]);
  const active=useRef(null);
  useEffect(()=>()=>active.current?.abort(),[]);
  function change(key,value,generated=false){setForm(prev=>({...prev,[key]:value,generated:{...prev.generated,[key]:generated}}));setError("");setResult(null);}
  async function submit(e){
    e.preventDefault();setBusy(true);setResult(null);setError("");
    const controller=new AbortController();active.current=controller;
    cancelPlacement();
    selectRoute(0);setChecking(false);
    try{
      if(e.nativeEvent.submitter?.value==="own-method"){
        const pair=await post("/api/plan",{mode:"method-inputs",reactant:form.reactant,target:form.target},controller.signal);
        if(!controller.signal.aborted)setChecking(pair);
      }else{
        setResult(await post("/api/plan",{...plannerRequest(form),mode:"routes",savedMethods:readMethods()},controller.signal));
      }
    }
    catch(e){if(!controller.signal.aborted)setError(e.message);}
    finally{if(!controller.signal.aborted)setBusy(false);}
  }
  const routes=result?.steps.length?[result.steps,...(result.alternatives??[])]:[];
  const current=routes[routeIndex];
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
  <div role="tabpanel" aria-labelledby="forward-tab" id="forward-panel" hidden={tab!=="forward"}><ForwardReaction built={built} build={build}/></div>
  <div role="tabpanel" aria-labelledby="planner-tab" id="planner-panel" hidden={tab!=="planner"}>
  <div className="routePlanner" aria-busy={busy}>
  <form hidden={!!checking || !!result?.steps.length} onSubmit={submit}><fieldset disabled={busy}>
    <div className="plannerFields"><div className="conversionForm">
    <h2>Plan a conversion</h2>
    <div className="conversionPair">
      <SchemeInput label="Starting material" fieldProps={destination("reactant")} displayName={libraryNames.get(form.reactant)} onBuild={build} onPlace={smiles=>change("reactant",smiles,true)} generated={form.generated?.reactant}
        placeholder="IUPAC name or SMILES" maxLength={160} required value={form.reactant} onChange={e=>change("reactant",e.target.value)}/>
      <div className="conversionArrow">
      <button type="button" className="swapMolecules" title="Swap starting material and target product" aria-label="Swap starting material and target product"
        onClick={()=>{
          setForm({...form,reactant:form.target,target:form.reactant,generated:{...form.generated,reactant:form.generated?.target,target:form.generated?.reactant}});
          setResult(null);setError("");
        }}>
        <svg viewBox="0 0 24 24" width="23" height="23" fill="none" stroke="currentColor" strokeWidth="1.7" strokeLinecap="round" strokeLinejoin="round" aria-hidden="true"><path d="M3 8h18l-5-5M21 16H3l5 5"/></svg>
      </button>
      <div className="reactionDirection" aria-hidden="true"/>
      </div>
      <SchemeInput label="Target product" fieldProps={destination("target")} displayName={libraryNames.get(form.target)} onBuild={build} onPlace={smiles=>change("target",smiles,true)} generated={form.generated?.target}
        placeholder="IUPAC name or SMILES" maxLength={160} required value={form.target} onChange={e=>change("target",e.target.value)}/>
    </div>
    <div className="conversionOptions">
      <SchemeInput label="Coupling partner (optional)" fieldProps={destination("partner")} displayName={libraryNames.get(form.partner)} onBuild={build} onPlace={smiles=>change("partner",smiles,true)} generated={form.generated?.partner}
        placeholder="IUPAC name or SMILES" maxLength={160} value={form.partner} onChange={e=>change("partner",e.target.value)}/>
    <label>Maximum steps<select value={form.depth} onChange={e=>change("depth",+e.target.value)}>{[1,2,3,4,5,6].map(n=><option key={n}>{n}</option>)}</select></label>
    <div className="conversionActions">
      <button type="submit" className="primary">{busy?"Working…":"Find route"}</button>
      <button type="submit" value="own-method">Check my method</button>
    </div>
    </div>
    <div className="reagentDrop" {...destination("choices")} role="group" tabIndex={0} aria-label="Reagents"
      onClick={e=>{if(!e.target.closest("button"))openLibrary();}}
      onKeyDown={e=>{
        if(e.target===e.currentTarget && (e.key==="Enter" || e.key===" ")){
          e.preventDefault();openLibrary();
        }
      }}>
      <strong>{choices.length?"Reagents":"Reagents (All)"}</strong>
      {choices.map((entry,i)=><div key={entry.name+i}><SelectedReagent name={entry.name}
        onRemove={()=>change("choices",choices.filter((_,j)=>j!==i))}/>
        <LiveDrawing label={entry.name} value={entry.smiles} immediate/></div>)}
    </div>
    {error && <p role="alert">{error}</p>}
    {result?.steps.length===0 && <><p role="status">{result.message}</p>
      {result.visited>0 && <Precedent reactant={form.reactant} target={form.target}/>}</>}
    </div>
    <SchemeLibrary panel={library} label="Reagent library" message={message} notify={notify}
      guide="Click to add a reagent or drag to the starting material, target product or coupling partner.">
      <ChemicalLibrary placement={placement}/>
    </SchemeLibrary></div>
    {!checking && !result?.steps.length && <SavedMethods/>}
  </fieldset></form>
    {checking && <MethodEditor form={form} start={checking.start} goal={checking.goal} fromRoutes={!!current} onBack={()=>setChecking(false)}/>}
    {current && !checking && <>
      <ResultHeader title={<>{current.length}-step route to <MoleculeName structure={current.at(-1).product}/></>} action="Plan new synthesis" onEdit={()=>setResult(null)}>
        {routes.length>1 && <label className="routeChoice" title="Shortest routes first, then simpler reagents. Saved methods are rechecked for this conversion.">Routes
          <select aria-label="Compare routes" value={routeIndex} onChange={e=>selectRoute(+e.target.value)}>
            {routes.map((steps,i)=><option key={i} value={i}>{i===0?"Recommended":"Route "+(i+1)}{steps[0].savedMethod?" · Your method":""} · {steps.length} step{steps.length!==1?"s":""} · {steps.map(s=>s.reagentFormula||s.reagent).join(" → ")}</option>)}
          </select>
        </label>}
        {current[0].savedMethod && <small role="status">From your saved method · Rechecked</small>}
        <button type="button" onClick={()=>setChecking({start:current[0].reactant,goal:current.at(-1).product})}>Check my method</button>
      </ResultHeader>
      {result.message && <p role="status">{result.message}</p>}
      <SequenceAnimation key={routeIndex} steps={current} replaceStep={async (index,item,signal)=>{
        const previous=current[index];
        const response=await post("/api/plan",{...plannerRequest(form),mode:"alternative",reactant:previous.reactant,
          target:previous.product,choice:item.reagent,groupId:item.groupId},signal);
        if(signal.aborted)return;
        const next=response.steps[0];
        if(next?.reactant!==previous.reactant || next.product!==previous.product || next.reagent!==item.reagent)
          throw Error("The alternative did not match this step. Your route is unchanged.");
        const updated=current.map((step,i)=>i===index?{...next,name:previous.name}:step);
        updated[0]={...updated[0],savedMethod:false};
        setResult({...result,...(routeIndex===0?{steps:updated}:{alternatives:result.alternatives.map((r,i)=>i===routeIndex-1?updated:r)})});
      }}/></>}
  </div></div></>;
}
