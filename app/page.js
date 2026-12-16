"use client";
import FullscreenButton from "./fullscreen-button";
import inputs from "../predictor_inputs.json";
import {SchemeStructure} from "./structure-drawing";
import {chemicalText,referenceIndex} from "./chemical-references";
import {MoleculeInput,MoleculeName,MoleculePlacement,rememberNames} from "./molecule-name";
import { useEffect, useMemo, useRef, useState } from "react";

import Builder from "./builder";
import BenzeneHome,{workspaces} from "./benzene-home";
import "./workspaces.css";
import "./studio.css";
import "./labs.css";
import "./chemtat.css";
import {ModelBoard,Glyph,Tool} from "./studio";
import ChemicalLibrary from "./chemical-library";
import StructuralIsomers from "./structural-isomers";
import StereoCompare from "./stereo-compare";
import {aromaticCaption} from "./aromatic-bonds";
import {bondFrame,chargeSigns,pairKey,reactionBonds} from "./reaction-bonds.mjs";
import dynamic from "next/dynamic";
const ReactionScene=dynamic(()=>import("./atom-camera").then(m=>m.Scene),{ssr:false});
const AtomCamera = dynamic(() => import("./atom-camera"), {ssr:false});
const NamedReactions = dynamic(()=>import("./route-planner").then(m=>m.NamedReactions),{ssr:false,loading:()=><p role="status">Loading named reactions...</p>});
const RoutePlanner = dynamic(() => import("./route-planner"), {ssr:false,loading:()=><p className="plannerLoading" role="status">Loading workspace…</p>});
const StereoDemo = dynamic(() => import("./stereo-demo"), {ssr:false});
const BondInspector = dynamic(() => import("./bond-inspector"), {ssr:false});

const initial = {substrate:"CCBr",generatedSubstrate:true, nucleophile:"Hydroxide", solvent:"DMSO", temperature:"Normal"};
const options = {
  nucleophile:Object.keys(inputs.donors),
  solvent:Object.keys(inputs.solvents),
  temperature:["Low","Normal","High"]
};

function lookupInput(entries,raw){
  const text=raw.trim().replace(/[−⁻]/g,"-");
  return Object.keys(entries).find(name=>{
    const {smiles,aliases}=entries[name];
    return (text.length>1 && smiles===text) || [name,...aliases].some(alias=>alias.toLowerCase()===text.toLowerCase());
  });
}

function useSchemeDrawings(form,active){
  const [images,setImages]=useState({});
  const raw=form.substrate.trim();
  const substrate=images["substrate:"+raw.toLowerCase()] && /(?:chloro|bromo|iodo)\w+ane$/i.test(raw)?raw.toLowerCase():raw;
  const nuc=(lookupInput(inputs.donors,form.nucleophile)||"").toLowerCase();
  const sol=(lookupInput(inputs.solvents,form.solvent)||"").toLowerCase();
  const donor=form.nucleophileSmiles || (nuc?"":form.nucleophile.trim());
  const ids={substrate:substrate && "substrate:"+substrate,
    nucleophile:donor?"donor:"+donor:nuc && "nucleophile:"+nuc};
  const pair=sol && ids.nucleophile && JSON.stringify([ids.nucleophile,sol,!!form.nucleophileSmiles]);
  const catalog=active && !images["solvent:water"];
  useEffect(()=>{
    if(!active)return;
    const fields=Object.fromEntries(Object.entries({substrate,donor})
      .filter(([role,value])=>value && !(role+":"+value in images)));
    const assess=!!pair && !(pair in images);
    if(!catalog && !assess && !Object.keys(fields).length)return;
    const controller=new AbortController();
    const timer=setTimeout(async()=>{
      try{
        const response=await fetch("/api/predict",{method:"POST",headers:{"Content-Type":"application/json"},
          body:JSON.stringify({mode:"scheme-preview",catalog,fields,assess,
            solvent:sol,nucleophile:form.nucleophile.trim(),nucleophileSmiles:form.nucleophileSmiles}),signal:controller.signal});
        if(!response.ok)throw Error();
        const {assessment,...drawings}=await response.json();
        if(assess)drawings[pair]=assessment;
        if(!controller.signal.aborted)setImages(prev=>({...prev,...drawings}));
      }catch{
        if(!controller.signal.aborted)setImages(prev=>({...prev,...(assess?{[pair]:null}:{}),...Object.fromEntries(Object.values(ids).filter(id=>id && !prev[id]).map(id=>[id,null]))}));
      }
    },catalog?0:260);
    return ()=>{clearTimeout(timer);controller.abort();};
  },[active,substrate,donor,catalog,pair]);
  return {images,ids,assessment:pair?images[pair]:null};
}

function ConditionPicker({field,label,value,onChange,children}){
  const [open,setOpen]=useState(false);
  const [filter,setFilter]=useState("");
  const [cursor,setCursor]=useState(-1);
  const list=useRef(null);
  const id="predict-"+field;
  const entries=field==="solvent"?inputs.solvents:inputs.donors;
  const matches=options[field].filter(name=>[name,...entries[name].aliases,entries[name].smiles]
    .some(term=>term.toLowerCase().includes(filter.trim().toLowerCase())));
  const selected=lookupInput(entries,value);
  function show(){
    setOpen(true);
    setFilter("");
    setCursor(-1);
  }
  function choose(name){
    onChange(name);
    setOpen(false);
  }
  useEffect(()=>{
    if(open)list.current?.scrollIntoView({block:"nearest"});
  },[open]);
  useEffect(()=>{
    if(cursor>=0)list.current?.children[cursor]?.scrollIntoView({block:"nearest"});
    else if(list.current)list.current.scrollTop=0;
  },[cursor,filter]);
  function navigate(event){
    if(event.key==="Escape" && open){
      event.preventDefault();
      setOpen(false);
    }else if(event.key==="ArrowDown" || event.key==="ArrowUp"){
      event.preventDefault();
      if(!open)show();
      const count=open?matches.length:options[field].length;
      if(count)setCursor(event.key==="ArrowDown"?(open?cursor+1:0)%count:(!open||cursor<=0?count-1:cursor-1));
    }else if(event.key==="Enter" && open && matches[cursor]){
      event.preventDefault();
      choose(matches[cursor]);
    }
  }
  return <div className="conditionPicker">
    <label className="conditionHeading" htmlFor={id}>{label}{children}</label>
    <div className="conditionEntry">
      <input id={id} role="combobox" aria-label={label} aria-expanded={open}
        aria-autocomplete="list" aria-controls={open?id+"-list":undefined}
        aria-activedescendant={open && cursor>=0?id+"-"+cursor:undefined}
        required maxLength={160} autoComplete="off" spellCheck={false} value={value}
        placeholder={field==="solvent"?"Solvent name or abbreviation":"Name, ion or SMILES"}
        onFocus={e=>{e.target.select();show();}} onClick={()=>{if(!open)show();}}
        onBlur={()=>setOpen(false)} onKeyDown={navigate}
        onChange={e=>{setFilter(e.target.value);setCursor(-1);setOpen(true);onChange(e.target.value);}}/>
      <button type="button" tabIndex={-1} aria-label={"Toggle "+label+" suggestions"} aria-expanded={open}
        onMouseDown={e=>e.preventDefault()} onClick={()=>{
          if(open)setOpen(false);
          else {document.getElementById(id).focus();show();}
        }}>
        <svg width="16" height="16" viewBox="0 0 16 16" aria-hidden="true"><path d="m4 6 4 4 4-4" fill="none" stroke="currentColor" strokeWidth="1.6"/></svg>
      </button>
    </div>
    {open && <div className="conditionMenu" id={id+"-list"} role="listbox" aria-label={label} ref={list}
      onMouseDown={e=>e.preventDefault()}>
      {matches.map((name,i)=><div role="option" key={name} id={id+"-"+i} aria-selected={name===selected}
        data-active={i===cursor} onClick={()=>choose(name)}>
        <span>{name}</span>{field==="solvent" && <small>εᵣ {entries[name].eps}</small>}
      </div>)}
      {!matches.length && <small>{field==="solvent"?"No matching solvent":"No suggestions · custom donors are checked automatically"}</small>}
    </div>}
  </div>;
}

function StrengthRating({label,action,rating,children}){
  const levels=["weak","moderate","strong"];
  const [open,setOpen]=useState(false);
  return <div className="strengthRating"
    onPointerEnter={e=>{if(e.pointerType==="mouse")setOpen(true);}}
    onPointerLeave={e=>{if(e.pointerType==="mouse")setOpen(false);}}
    onBlur={()=>setOpen(false)} onKeyDown={e=>{if(e.key==="Escape")setOpen(false);}}>
    <button type="button" aria-expanded={open}
      onFocus={e=>{if(e.target.matches(":focus-visible"))setOpen(true);}}
      onClick={e=>{if(e.detail===0 || e.nativeEvent.pointerType!=="mouse")setOpen(v=>!v);else setOpen(true);}}>
      <span className="strengthHeading"><b>{label}</b><strong>{rating.level}</strong></span>
      <span className="strengthMeter" aria-hidden="true">
        {levels.map((level,i)=><span key={level} data-lit={i<=levels.indexOf(rating.level)}/>)}
      </span>
    </button>
    {open && <div className="strengthExplanation">
      <b>{action}</b>
      <p>{children}</p>
      <p><b>Why {rating.level}?</b> {rating.reason}</p>
    </div>}
  </div>;
}

function ReagentStrength({assessment,reaction,children}){
  const base=assessment?.base;
  return <div className="nucleophileStrength">
      <div className="strengthPair">
        {children}
        {base && <>
        <StrengthRating label="Nucleophile" action="Substitution (SN2)" rating={assessment}>
          A stronger nucleophile attacks an accessible carbon faster, replacing the leaving group.
        </StrengthRating>
        <StrengthRating label="Base" action="Elimination (E2)" rating={base}>
          A stronger base removes a neighbouring hydrogen more readily. A double bond forms as the leaving group departs.
        </StrengthRating>
        </>}
      </div>
    {!base?<p role="status">{assessment===undefined?"Checking the reagent and solvent...":"Choose a supported reagent and solvent to estimate strength."}</p>:<>
      <p className="pathwayEffect"><b>Which pathway is favoured? </b>
        {reaction==="E1"?"In E1 the leaving group leaves first. Even a weak base can then remove a neighbouring proton. A strong base usually favours E2 instead.":reaction==="E2" && base.level!=="strong"?"E2 normally requires a strong base. Try ethoxide or tert-butoxide.":base.effect}
      </p>
      <details><summary>How do the pathways compete?</summary>
        <p>A reagent can be strong in both roles. A bulky base such as tert-butoxide can reach a hydrogen more easily than a crowded carbon, so it often favours E2 over SN2 when a suitably aligned hydrogen is present.</p>
        <p>In SN1 and E1, the leaving group departs first, forming a carbocation. A nucleophile can then bond to the positively charged carbon (SN1), or a base can remove a neighbouring hydrogen to form a double bond (E1). Neither route requires a strong reagent.</p>
      </details>
    </>}
  </div>;
}

function ConditionSlider({label,values,value,onChange}){
  return <div className="conditionSlider">
    <label><span>{label}</span><strong>{value}</strong>
      <input type="range" aria-label={label} aria-valuetext={value} min="0" max={values.length-1}
        step="1" value={values.indexOf(value)} onChange={e=>onChange(values[e.target.valueAsNumber])}/>
    </label>
    <div aria-hidden="true">{values.map(v=><span key={v}>{v}</span>)}</div>
  </div>;
}

function MechanismLegend({row,contacts,fullscreen}){
  const substitution=row.family==="SN1" || row.family==="SN2";
  function key(label,color,dash,arrow=false){
    return <span><svg width="28" height="12" viewBox="0 0 28 12" aria-hidden="true">
      <path d={arrow?"M1 6H21":"M1 6H27"} stroke={color} strokeWidth="2" strokeDasharray={dash}/>
      {arrow && <path d="M19 1L28 6 19 11Z" fill={color}/>}
    </svg>{label}</span>;
  }
  return <div className="mechanismLegend" role="group" aria-label="Animation legend">
    {substitution && key("Productive attack","#08796b",undefined,true)}
    {substitution && key("Disfavored attack","#ab312e","5 2",true)}
    {key("Partial bond","#a66d2f","5 3")}
    {substitution && contacts && key("Close contact","#cd3838","3 3")}
    {!substitution && key("Forming π bond","#527179",fullscreen?undefined:"4 3")}
  </div>;
}

function Model({setClouds,setContacts,...props}){
  const [help,setHelp]=useState(false);
  const viewerTools=<>
    <Tool name="orbit" label="Electron clouds" active={props.clouds} onClick={()=>setClouds(v=>!v)}/>
    <Tool name="contacts" label="Close contacts" active={props.contacts} onClick={()=>setContacts(v=>!v)}/>
    <Tool name="help" label="3D viewer help" active={help} onClick={()=>setHelp(v=>!v)}/>
  </>;
  const [zoom,setZoom]=useState(1),[resetKey,reset]=useState(0);
  return <ModelBoard viewerTools={viewerTools} zoom={zoom} setZoom={setZoom} onReset={()=>reset(v=>v+1)}>
    {help && <div className="reactionHelp" role="status">Drag to rotate. Scroll or pinch to zoom. Click an atom for its view or a bond for orbitals. δ indicates partial charge.</div>}
    <ReactionScene {...props} inline zoom={zoom} eye={-1} resetKey={resetKey}/>
  </ModelBoard>;
}

function ReactionAnalysis({result,active,onSelect,pinned,pin,children}){
  const [preview,showDetail]=useState(null);
  const detail=pinned?active:preview;
  const scores=Object.entries(result.scores).filter(([name])=>result.rows.some(r=>r.family===name));
  function chooseMechanism(name){
    pin(true);
    if(active!==name)onSelect(result.rows.findIndex(r=>r.family===name));
  }
  const position=scores.findIndex(([name])=>name===active);
  return <div className="reactionAnalysis">
    {scores.length>0 && <>
      <h2>Mechanism estimates</h2>
      <div className="scores">{scores.map(([name,score])=>
        <button key={name} type="button" className="percentButton" aria-expanded={detail===name} aria-pressed={active===name}
          onPointerEnter={e=>{if(e.pointerType!=="touch")showDetail(name);}}
          onPointerLeave={e=>{if(e.pointerType!=="touch")showDetail(null);}}
          onFocus={()=>showDetail(name)} onBlur={()=>showDetail(null)}
          onClick={()=>chooseMechanism(name)}
          onKeyDown={e=>{if(e.key==="Escape")showDetail(null);}}>
          <small>{name}</small><strong>{score}%</strong></button>)}</div>
      {scores.length>1 && position>=0 && <div className="mechanismSlider" style={{"--count":scores.length}}>
        <div aria-hidden="true">{scores.map(([name])=><span key={name}/>)}</div>
        <input type="range" min="0" max={scores.length-1} step="1" value={position}
          aria-label="Choose reaction mechanism" aria-valuetext={active+" "+scores[position][1]+"%"}
          onChange={e=>chooseMechanism(scores[e.target.valueAsNumber][0])}/>
      </div>}
    </>}
    {detail && result.explanations[detail] && <aside className="teachingPoint">
        {pinned && <button type="button" className="closeReason" aria-label="Close explanation"
          onClick={()=>{showDetail(null);pin(false);}}>×</button>}
        <div role="status"><strong>Why {detail}?</strong><p>{result.explanations[detail]}</p></div>
      </aside>}
    {scores.length>0 && !detail && <div className="scoreHint">{scores.length>1?"Drag the slider to switch pathways.":"Select a percentage to see why."}</div>}
    {!scores.length && !detail && result.explanations[active] && <button type="button" onClick={()=>pin(true)}>Why {active}?</button>}
    {children}
    <p>{result.context}</p>
    {result.rates && <details>
      <summary>Substitution rate trends</summary>
      <p><b>SN1 · {result.rates.sn1Trend}</b> — {result.rates.ion} Rate ∝ [substrate].</p>
      <p><b>SN2 · {result.rates.sn2Trend}</b> — {result.rates.attack} Rate ∝ [substrate][nucleophile].</p>
      <small>Structural trends compare substrates under otherwise similar conditions. Absolute rates require experimental rate constants.</small>
    </details>}
    {result.uncertainties.length>0 && <details><summary>What is uncertain for this substrate?</summary><ul>{result.uncertainties.map(note=><li key={note}>{note}</li>)}</ul></details>}
  </div>;
}

function Results({result,embedded=true}){
  const [pinned,pin]=useState(true);
  const [index,select]=useState(0), [view,setView]=useState("3D"), [t,seek]=useState(0), [playing,play]=useState(false);
  const [clouds,setClouds]=useState(false),[contacts,setContacts]=useState(true);
  const viewer=useRef(null);
  useEffect(()=>{
    if(embedded || !viewer.current?.getClientRects().length)return;
    viewer.current.focus({preventScroll:true});
    const workspace=viewer.current.closest(".predictorGrid");
    const preview=viewer.current.querySelector(".timeline, .pair");
    if(workspace.getBoundingClientRect().top<0 || preview?.getBoundingClientRect().bottom>window.innerHeight){
      workspace.scrollIntoView({block:"start"});
    }
  },[result,embedded]);
  const row=result.rows[index], frame=row?.frames[t];
  const [chemical,setChemical]=useState(null);
  const highlighted=chemical?.row===row?chemical?.atoms:null;
  const refs=useMemo(()=>{
    const sites=row?.cameraAtoms??{};
    const aliases={"leaving group":["departing group"],"reaction center":["reacting carbon"],
      "β-hydrogen":["beta hydrogen","β-H"],"beta carbon":["β-carbon"]};
    const targets=Object.entries(sites).map(([name,i])=>({terms:[name,...(aliases[name]??[])],atoms:[i]}));
    return referenceIndex([...targets,...(row?.textTargets??[])]);
  },[row]);
  const linked=text=>chemicalText(text,refs,highlighted,target=>{
    play(false);setChemical(highlighted===target.atoms?null:{row,atoms:target.atoms});
  });
  const [inspection,inspect]=useState(null);
  const catalog=useMemo(()=>reactionBonds(row),[row]);
  const orbitals=view==="Bond orbitals" && !!catalog?.bonds.length;
  const signs=useMemo(()=>frame?chargeSigns(frame,row.cameraAtoms,row.frames[0][0]):[],[row,frame]);
  const geometry=useMemo(()=>orbitals && frame?{...bondFrame(catalog,frame),signs}:null,[orbitals,catalog,frame,signs]);
  function inspectPair(pair){
    const i=catalog.indices.get(pairKey(...pair));
    if(i!==undefined){play(false);inspect(i);setView("Bond orbitals");}
  }
  const point=row?.teachingPoints?.find(p=>p.frame===t);
  const [attempt,setAttempt]=useState(null);
  const selected=point && attempt?.point===point?attempt:null;
  const trial=point?.approaches?.[selected?.index]?selected:null;
  function tryApproach(index){play(false);setAttempt(index==null?null:{point,index});}
  function setTime(value){setAttempt(null);seek(value);}
  function selectPathway(next){
    pin(true);
    play(false);
    setChemical(null);
    inspect(null);
    setTime(0);
    select(next);
  }
  useEffect(()=>{
    if(!playing)return;
    const next=t+1;
    const timer=setTimeout(()=>{
      seek(next);
      if(next>=100 || row.teachingPoints?.some(p=>p.frame===next))play(false);
    },80);
    return ()=>clearTimeout(timer);
  },[playing,t,row]);
  const caption=point?<aside className="teachingPoint" role="status"><strong>{linked(point.title)}</strong><p>{linked(point.text)}</p></aside>:<p>{linked(frame?.[5])}</p>;
  const dialog = useRef(null);
  const [immersive,setImmersive] = useState(false);
  const legend=row && <MechanismLegend row={row} contacts={contacts} fullscreen={immersive}/>;
  const [initialEye,setInitialEye]=useState(-1);
  function openCamera(atom=-1){
    setInitialEye(atom);
    const panel=dialog.current;
    panel.showModal();
    setImmersive(true);
    // Dialogs cannot themselves be fullscreen elements. Put the document
    // into fullscreen, then raise the modal above the fullscreen layer.
    document.documentElement.requestFullscreen?.().then(()=>{
      if(panel.open){panel.close();panel.showModal();}
      else if(document.fullscreenElement)document.exitFullscreen().catch(()=>{});
    }).catch(()=>{});
  }
  function closeCamera(){
    if(document.fullscreenElement)document.exitFullscreen().catch(()=>{});
    dialog.current?.close();
    setImmersive(false);
    play(false);
  }
  useEffect(()=>{
    const panel=dialog.current;
    if(!immersive || !panel)return;
    const onFullscreen=()=>{if(!document.fullscreenElement)closeCamera()};
    document.addEventListener("fullscreenchange",onFullscreen);
    return ()=>document.removeEventListener("fullscreenchange",onFullscreen);
  },[immersive]);
  function togglePlayback(){
    setAttempt(null);
    if(t===100)seek(0);
    play(!playing);
  }
  const structures = row && <div className="pair">{[[result.reactant,"Reactant"],[row.afterProtonLoss?.image??row.image,row.afterProtonLoss?"Product after proton loss":"Product"]].map(([src,label])=><figure key={label}><img src={src} alt={label+" bond-line structure"}/><figcaption>{label}</figcaption></figure>)}</div>;
  const timeline=<div className="timeline"><button onClick={togglePlayback}>{playing?"Pause":point?"Continue":"Play"}</button><input aria-label="Mechanism timeline" type="range" min="0" max="100" value={t} onChange={e=>{play(false);setTime(Number(e.target.value))}}/><output>{t}%</output></div>;
  const transition=row?.family==="SN2"?row.teachingPoints?.[0]:null;
  const inspector=geometry && <BondInspector key={index} geometry={geometry} onSelect={i=>{if(i>=0)play(false);inspect(i);}}
    selection={inspection??-2}/>;
  const viewSwitch=fullscreen=><div className="viewSwitch">{[...(!fullscreen?["2D"]:[]),"3D",...(catalog?.bonds.length?["Bond orbitals"]:[])].map(v=>
    <button key={v} type="button" aria-pressed={view===v} onClick={()=>{setView(v);if(v==="Bond orbitals")inspect(null);if(v==="2D")play(false);}}>{v}</button>)}</div>;
  const controls = <>
    {row?.aromaticStrokes?.length>0 && <small>{aromaticCaption}</small>}
    <div className="mechanismTools">
    {orbitals && transition && <button disabled={t===transition.frame} onClick={()=>{play(false);setTime(transition.frame);}}>Jump to transition state</button>}
    {immersive && !orbitals && <div className="checks"><label><input type="checkbox" checked={clouds} onChange={e=>setClouds(e.target.checked)}/> Electron clouds</label><label><input type="checkbox" checked={contacts} onChange={e=>setContacts(e.target.checked)}/> Close contacts</label></div>}
    </div>
  </>;
  const productStructure=r=>r.afterProtonLoss?.smiles??r.smiles;
  const productOptions=new Map();
  result.rows.forEach((candidate,i)=>{
    const structure=productStructure(candidate);
    if(!productOptions.has(structure) || candidate.family===row.family)productOptions.set(structure,i);
  });
  const elimination=row?.family==="E1" || row?.family==="E2";
  const products=elimination?result.rows.filter(r=>r.family===row.family)
    .sort((a,b)=>Number(b.productRank==="Predicted major")-Number(a.productRank==="Predicted major")):[];
  function showElimination(product){
    selectPathway(result.rows.indexOf(product));
    setView("3D");
    play(product.frames.length>0);
    if(window.matchMedia("(max-width: 800px)").matches)viewer.current.scrollIntoView({block:"start"});
  }
  const model=row ? <div className="mechanismView" ref={viewer} role="region" aria-label="Molecular view" tabIndex={-1}>
    <div className="mechanismHeader">
      <h2>Molecular view</h2>
      {viewSwitch(false)}
    </div>
    <label className="pathwayPicker">Predicted product<select value={productOptions.get(productStructure(row))} onChange={e=>selectPathway(Number(e.target.value))}>
      {Array.from(productOptions,([structure,i])=><option key={structure} value={i}><MoleculeName structure={structure}/></option>)}
    </select></label>
    {view==="2D"?structures:frame?<><div className="mechanismCanvas">
      {orbitals?(!immersive && inspector):<Model setClouds={setClouds} setContacts={setContacts} row={row} t={t} signs={signs} onPick={openCamera} onBond={inspectPair} onTrial={tryApproach} trial={trial} pinned={selected?.index} clouds={clouds} contacts={contacts} highlighted={highlighted}>{legend}</Model>}
      <FullscreenButton onClick={()=>openCamera()}/>
      {!immersive && timeline}
    </div>
    {!immersive && <div className="mechanismCaption">{caption}</div>}
    <dialog ref={dialog} className="cinema" onCancel={closeCamera} aria-label="Fullscreen mechanism viewer">
      {immersive && <div className="cinemaLayout">
        <div className="toolbar"><h2>{row.path}</h2>{viewSwitch(true)}<button onClick={closeCamera}>Exit fullscreen</button></div>
        <div className="cameraBoard">
          {orbitals?inspector:<AtomCamera signs={signs} initialEye={initialEye} row={row} t={t} clouds={clouds} contacts={contacts} onBond={inspectPair} onTrial={tryApproach} trial={trial} pinned={selected?.index} highlighted={highlighted}>{legend}</AtomCamera>}
          {timeline}
        </div>
        {caption}{controls}
      </div>}
    </dialog>
    </>:<>{structures}<p>{row.geometryNote || "3D coordinates are unavailable for this pathway."} Its reactant and product are shown in 2D.</p></>}
    {row.afterProtonLoss && (view==="2D" || !frame) && <p className="pathwayEffect">The positively charged intermediate transfers a proton to another molecule of the nucleophile, forming <b><MoleculeName structure={row.afterProtonLoss.smiles}/></b>.</p>}
    {!elimination && result.rows.some(r=>r.family===row.family && r.productRank) && <section className="productComparison" aria-label="Product selectivity">
      {result.rows.map((r,i)=>r.family===row.family && r.productRank && <details key={r.path+r.smiles} open={r.productRank==="Predicted major"}>
        <summary>{r.productRank} within {r.family} · <MoleculeName structure={r.smiles}/><img className="productThumb" src={r.image} alt="Compact product structure"/></summary><img src={r.image} alt="Product structure"/><p>{r.rankReason}</p>
        <button onClick={()=>{selectPathway(i);viewer.current.focus({preventScroll:true});viewer.current.scrollIntoView({block:"start"});}}>Explore this product</button>
      </details>)}</section>}
    {!elimination && new Set(result.rows.map(r=>r.smiles)).size>1 && !result.rows.some(r=>r.productRank) && <p>Several products are possible. Their major/minor order is unresolved under these conditions.</p>}
    </div>:<p role="status">No products predicted for these inputs.</p>;
  return <>{embedded?model:<section className="analysis">{model}</section>}
    <ReactionAnalysis result={result} active={row?.family} onSelect={selectPathway} pinned={pinned} pin={pin}>
      {products.length>1 && <section className="eliminationProducts" aria-label={row.family+" products"}>
        {products.map((product,i)=><button type="button" key={product.smiles}
          aria-pressed={product===row} onClick={()=>showElimination(product)}>
          <img src={product.image} alt=""/>
          <span><small>{product.productRank??"Product "+(i+1)}</small>
            <b><MoleculeName structure={product.smiles}/></b></span>
          {product.frames.length?<Glyph name="play"/>:<small>2D</small>}
        </button>)}
        <p>{row.rankReason??"The major and minor products cannot be distinguished under these conditions."}</p>
      </section>}
      {view!=="2D" && frame && !immersive && (orbitals || row.aromaticStrokes?.length>0) && <div className="mechanismNotes">
        {controls}
        {orbitals && <small>Orbital shapes and overlap are schematic. Teal and rust indicate opposite phases.</small>}
      </div>}
    </ReactionAnalysis></>;
}

const isomerTopics=[{id:"stereochemistry",name:"Stereochemistry"},{id:"structural-isomerism",name:"Structural isomerism"},{id:"polarimetry",name:"Optical rotation"}];
const destinations=[...workspaces,...isomerTopics];

export default function Page(){
  const [form,setForm]=useState(initial),[result,setResult]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  const [mode,setMode]=useState("home"),[visited,visit]=useState(false);
  const [pending,setPending]=useState(null);
  const [compact,setCompact]=useState(false);
  useEffect(()=>{
    const read=()=>{
      const id=window.location.hash.slice(1);
      const destination=destinations.some(w=>w.id===id)?id:"home";
      const workspace=["stereochemistry","structural-isomerism"].includes(destination)?"isomerism":destination;
      setPending(prev=>prev?.workspace===workspace?prev:null);
      setMode(destination);
      if(destination!=="home")visit(true);
    };
    read();window.addEventListener("hashchange",read);
    return ()=>window.removeEventListener("hashchange",read);
  },[]);
  const navigate=id=>{window.location.hash=id;};
  const isomerism=mode==="isomerism" || isomerTopics.some(topic=>topic.id===mode);
  const isomerTopic=mode==="isomerism"?"stereochemistry":mode;
  const [pair,setPair]=useState({a:"",b:""}),[buildSlot,setBuildSlot]=useState(null);
  const setStructure=(k,value,generated=false)=>setPair(prev=>({...prev,[k]:value,generated:{...prev.generated,[k]:generated}}));
  const [routeInput,setRouteInput]=useState(null);
  const [plannerVisited,visitPlanner]=useState(false);
  useEffect(()=>{if(mode==="organic-synthesis")visitPlanner(true);},[mode]);
  function openBuilder(destination){setBuildSlot(destination);navigate("molecule-builder");}
  function sendToWorkspace(workspace,smiles,name){
    const known=name && !/unavailable|looking|fetching/i.test(name);
    // Library names can be synonyms. Keep the structure-based IUPAC cache intact.
    if(known && mode==="molecule-builder")rememberNames([[smiles,name]]);
    setPending({workspace,smiles,name:known?name:"the built molecule"});
    if(workspace==="substitution-elimination"){setResult(null);setError("");}
    if(workspace==="organic-synthesis")setRouteInput({slot:"prepare"});
    setBuildSlot(null);
    navigate(mode==="molecule-builder" && workspace==="isomerism" && buildSlot==="structural-isomerism"?buildSlot:workspace);
  }
  function fromBuilder(substrate,reaction){
    setForm({...form,substrate,reaction,generatedSubstrate:true}); setError("");setResult(null);navigate("substitution-elimination");
  }
  async function predict(e){
    e.preventDefault();
    const request={...form,includeScoredPaths:true};
    if(!solventRef){
      setError("Choose a listed pure solvent with a known dielectric constant. Mixtures are not supported.");
      return;
    }
    setBusy(true);setError("");setResult(null);
    try{const response=await fetch("/api/predict",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(request)});
      const data=await response.json();if(!response.ok)throw Error(data.error||"Prediction failed.");setResult(data);
    }catch(e){setError(e.message)}finally{setBusy(false)}
  }
  const solventRef=inputs.solvents[lookupInput(inputs.solvents,form.solvent)];
  const {images,ids,assessment}=useSchemeDrawings(form,mode==="substitution-elimination" && !result);
  const donorLabel=form.reaction?.startsWith("E")?"Base":"Nucleophile";
  const labTitles={"molecule-builder":"Structure editor","molecule-search":"Chemical library"};
  return <>{mode==="home" && <BenzeneHome/>}{visited && <main hidden={mode==="home"} className="workspace studio" data-lab={isomerTopic} data-compact={compact}><header className="masthead"><strong><a className="workspaceHome" href="#home" aria-label="Chemtat home" title="Chemtat home"><Glyph name="ring"/></a></strong>
    <nav className="workModes" aria-label="Workspace">{workspaces.map(w=><button key={w.id} aria-label={w.name} title={w.name} aria-pressed={mode===w.id || (w.id==="isomerism" && isomerism)} onClick={()=>navigate(w.id)}><Glyph name={w.icon}/><span>{w.short}</span></button>)}</nav>
    <button type="button" className="sidebarSize" aria-label={compact?"Show workspace labels":"Collapse sidebar"} title={compact?"Show workspace labels":"Collapse sidebar"} onClick={()=>setCompact(v=>!v)}><Glyph name="panel"/></button>
    <select className="mobileWorkspace" aria-label="Switch workspace" value={isomerism?"isomerism":mode} onChange={e=>navigate(e.target.value)}>
      {workspaces.map(w=><option key={w.id} value={w.id}>{w.name}</option>)}
    </select></header>
  <MoleculePlacement.Provider value={pending && {...pending,clear:()=>setPending(current=>current===pending?null:current)}}>
  {pending && <div className="placementGuide">
    <span role="status" id="placement-guide">{pending.workspace==="molecule-builder"
      ? <>Click an atom on the current molecule to attach <strong>{pending.name}</strong>, or start with it.</>
      : <>Click a highlighted field to insert <strong>{pending.name}</strong>.</>}</span>
    <button type="button" onClick={()=>setPending(null)}>Cancel</button>
  </div>}
  {labTitles[mode] && <div className="workspaceTitle labTitle">
    <h1>{destinations.find(w=>w.id===mode)?.name}</h1>
    <span><Glyph name={mode==="molecule-builder"?"cube":"ring"}/>{labTitles[mode]}</span>
  </div>}
  {mode==="molecule-search" && <ChemicalLibrary standalone sendToWorkspace={sendToWorkspace}/>}
  {isomerism && <><div className="workspaceTitle"><h1>Isomerism</h1><nav className="isomerChoices" aria-label="Isomerism topics">{isomerTopics.map(({id,name})=><a key={id} href={"#"+id} aria-current={isomerTopic===id?"page":undefined}>{name}</a>)}</nav></div>
    {mode==="structural-isomerism" && <StructuralIsomers build={()=>openBuilder("structural-isomerism")}/>}</>}
  {isomerTopic==="stereochemistry" && <StereoCompare values={pair} change={setStructure} build={()=>openBuilder("isomerism")}/>}
  {mode==="polarimetry" && <StereoDemo/>}
  {mode==="named-reactions" && <NamedReactions onPlan={reaction=>{setRouteInput({slot:"named",reaction});navigate("organic-synthesis");}}/>}
  {(mode==="organic-synthesis" || plannerVisited) && <div className="synthesisWorkspace" hidden={mode!=="organic-synthesis"}><RoutePlanner built={routeInput} build={()=>openBuilder("organic-synthesis")}/></div>}
  <div hidden={mode!=="molecule-builder"}><Builder requestedDestination={buildSlot==="structural-isomerism"?"isomerism":buildSlot} sendToWorkspace={sendToWorkspace}/></div>
  <div hidden={mode!=="substitution-elimination"}><div className="predictorGrid">
  {result && <button type="button" className="primary newPrediction" onClick={()=>setResult(null)}>Predict new reaction</button>}
  <div className="predictorConditions" hidden={!!result}>
  <form className="predictScheme" onSubmit={predict} aria-busy={busy} onChange={()=>setError("")}>
  <div className="schemeHeading"><h2>Reaction scheme</h2>
  <label>Reaction<select value={form.reaction||"Compare pathways"} onChange={e=>setForm({...form,reaction:e.target.value})}>{["Compare pathways","SN1","SN2","E1","E2"].map(v=><option key={v}>{v}</option>)}</select></label></div>
  <div className="schemeInputs">
  <div className="schemeSubstrate">
  <MoleculeInput label="Substrate" placeholder="IUPAC name or SMILES" onBuild={()=>openBuilder("substitution-elimination")} onPlace={smiles=>setForm(prev=>({...prev,substrate:smiles,generatedSubstrate:true}))} generated={form.generatedSubstrate} required maxLength={160} value={form.substrate} onChange={e=>setForm({...form,substrate:e.target.value,generatedSubstrate:false})}/>
  <SchemeStructure src={images[ids.substrate]} pending={!!ids.substrate} label="Substrate"/>
  </div>
  <div className="schemeConditions">
  <div className="schemeMedium">
    <ConditionPicker field="solvent" label="Solvent" value={form.solvent} onChange={solvent=>setForm(prev=>({...prev,solvent}))}>
      {solventRef && <small title="Dielectric constant of the pure solvent at the reference temperature. The temperature slider does not change this value.">εᵣ = {solventRef.eps} at {solventRef.temperature} °C</small>}
    </ConditionPicker>
    <ConditionSlider label="Temperature" values={options.temperature} value={form.temperature} onChange={temperature=>setForm({...form,temperature})}/>
  </div>
  <button className="primary" disabled={busy}>{busy?"Predicting…":"Predict reaction →"}</button>
  </div>
  <div className="schemeUnknown"><span aria-hidden="true">?</span>Product</div>
  </div>
  <div className="schemeSettings">
  <ReagentStrength assessment={assessment} reaction={form.reaction}>
    <div className="schemeReagent">
      <ConditionPicker field="nucleophile" label={donorLabel} value={form.nucleophile}
        onChange={nucleophile=>setForm(prev=>({...prev,nucleophile,nucleophileSmiles:undefined}))}/>
      <SchemeStructure src={images[ids.nucleophile]} pending={!!ids.nucleophile} label={donorLabel}/>
    </div>
  </ReagentStrength>
  </div>
  {error && <p role="alert">{error}</p>}</form>
  {mode==="substitution-elimination" && <details className="workspaceLibrary"><summary>Search the chemical library</summary>
    <ChemicalLibrary actions={entry=>entry.smiles && <div className="libraryActions"><button type="button" onClick={()=>fromBuilder(entry.smiles,"Compare pathways")}>Use as predictor substrate</button>
      <button type="button" disabled={!entry.donor} onClick={()=>{setForm({...form,nucleophile:entry.name,nucleophileSmiles:entry.smiles});setResult(null);setError("");navigate("substitution-elimination");}}>Use as nucleophile</button>
      {!entry.donor && <small>No single supported donor site in this structure.</small>}</div>}/>
  </details>}
  </div>
  {result && <Results result={result} embedded={false}/>}
  </div></div></MoleculePlacement.Provider></main>}</>;
}
