"use client";
import FullscreenButton from "./fullscreen-button";
import {chemicalText,referenceIndex} from "./chemical-references";
import {elementColor} from "./element-colors";
import {MoleculeInput,MoleculeName} from "./molecule-name";
import { useEffect, useId, useMemo, useRef, useState } from "react";

import Builder from "./builder";
import RoutePlanner from "./route-planner";
import BenzeneHome,{workspaces} from "./benzene-home";
import "./workspaces.css";
import "./studio.css";
import "./labs.css";
import {ModelBoard,Glyph} from "./studio";
import ChemicalLibrary from "./chemical-library";
import StructuralIsomers from "./structural-isomers";
import StereoCompare from "./stereo-compare";
import Resonance from "./resonance";
import {animateTrial} from "./approach-trial";
import {aromaticCaption, aromaticSegments} from "./aromatic-bonds";
import {bondFrame,pairKey,reactionBonds} from "./reaction-bonds.mjs";
import dynamic from "next/dynamic";
const AtomCamera = dynamic(() => import("./atom-camera"), {ssr:false});
const StereoDemo = dynamic(() => import("./stereo-demo"), {ssr:false});
const BondInspector = dynamic(() => import("./bond-inspector"), {ssr:false});

const initial = {substrate:"CCBr",generatedSubstrate:true, nucleophile:"Hydroxide", solvent:"DMSO", strength:"strong", temperature:"Normal"};
const options = {
  nucleophile:["Ammonia","Hydroxide","Cyanide","Chloride","Bromide","Iodide","Methanol","Ethanol","Water"],
  solvent:["Water","Methanol","Ethanol","Acetone","DMSO","Acetonitrile","Ether","Hexane"],
  strength:["auto","strong","weak"], temperature:["Low","Normal","High"]
};

function Model({frame,radii,clouds,contacts,onPick,onBond,onTrial,trial,point,aromaticStrokes,sites,highlighted}) {
  const [angle,rotate] = useState([.55,-.2]);
  const pointer = useRef(null);
  const [atoms, coords, bonds, partial, near] = frame;
  const center = [0,1,2].map(k=>coords.reduce((s,p)=>s+p[k],0)/coords.length);
  const extents=coords.concat((point?.approaches??[]).map(path=>path.start));
  const radius = Math.max(1,...extents.map(p=>Math.hypot(...p.map((v,k)=>v-center[k]))));
  const scale = 127/radius;
  const [yaw,pitch] = angle;
  const project = p=>{
    const [x,y,z]=p.map((v,k)=>v-center[k]);
    const depth=z*Math.cos(yaw)-x*Math.sin(yaw);
    return [260+scale*(x*Math.cos(yaw)+z*Math.sin(yaw)),150-scale*(y*Math.cos(pitch)-depth*Math.sin(pitch)),y*Math.sin(pitch)+depth*Math.cos(pitch)];
  };
  const points=coords.map(project);
  const marker=useId().replace(/:/g,""), ghost=useRef(null), clash=useRef(null);
  const approach=point?.approaches?.[trial?.index];
  useEffect(()=>{
    if(!approach || !ghost.current)return;
    return animateTrial(approach,(position,amount)=>{
      const [x,y]=project(position);
      ghost.current?.setAttribute("transform",`translate(${x} ${y})`);
      clash.current?.setAttribute("opacity",String(amount*.8));
    });
  },[trial,approach,angle,frame]);
  const order = atoms.map((_,i)=>i).sort((a,b)=>points[a][2]-points[b][2]);
  const line=([a,b],i,color,width,dash)=> <line key={i} x1={points[a][0]} y1={points[a][1]} x2={points[b][0]} y2={points[b][1]} stroke={color} strokeWidth={width} strokeDasharray={dash}/>;
  return <ModelBoard onReset={()=>rotate([.55,-.2])}><svg viewBox="0 0 520 300" className="space" aria-label="3D reaction model. Drag or use arrow keys to rotate." tabIndex={0}
    onKeyDown={e=>{if(e.key.startsWith("Arrow")){e.preventDefault();rotate(([x,y])=>[x+({ArrowLeft:-.12,ArrowRight:.12}[e.key]||0),y+({ArrowUp:-.12,ArrowDown:.12}[e.key]||0)]);}}}
    onPointerDown={e=>{
      if(e.button!==0 || !e.isPrimary || e.target.closest("[data-approach]")){pointer.current=null;return;}
      pointer.current={x:e.clientX,y:e.clientY,startX:e.clientX,startY:e.clientY,atom:e.target.closest("[data-atom]")?.dataset.atom,
        bond:e.target.closest("[data-bond]")?.dataset.bond,drag:false};
      e.currentTarget.setPointerCapture(e.pointerId);
    }}
    onPointerUp={()=>{const g=pointer.current;pointer.current=null;if(!g||g.drag)return;
      if(g.atom!==undefined)onPick(Number(g.atom));else if(g.bond)onBond(g.bond.split("-").map(Number));}}
    onLostPointerCapture={()=>pointer.current=null}
    onPointerMove={e=>{const g=pointer.current;if(!g)return;
      if(Math.hypot(e.clientX-g.startX,e.clientY-g.startY)>4)g.drag=true;
      if(g.drag){const dx=e.clientX-g.x,dy=e.clientY-g.y;rotate(([a,b])=>[a+dx/90,b+dy/90]);g.x=e.clientX;g.y=e.clientY;}
    }}>
    {clouds && order.map(i=><circle key={i} cx={points[i][0]} cy={points[i][1]} r={scale*radii[i]} fill="#7ebad1" fillOpacity=".14" stroke="#88bacc" strokeOpacity=".36"/>)}
    <g>{bonds.map((b,i)=>line(b,i,"#74848a",3))}</g>
    {aromaticSegments(coords,aromaticStrokes).map((edge,i)=>{
      const [a,b]=edge.map(project);
      return <line key={"aromatic"+i} className="aromaticBond pickBond" data-bond={pairKey(...aromaticStrokes[i])} x1={a[0]} y1={a[1]} x2={b[0]} y2={b[1]} stroke="#527179" strokeWidth="2.4"/>;
    })}
    <g>{partial.map((b,i)=>line(b,i,"#a66d2f",1+3*b[2],"5 3"))}</g>
    {(frame[6]||[]).map(([a,b,order])=>{
      const [x,y]=points[a], [u,v]=points[b], len=Math.hypot(u-x,v-y)||1;
      const dx=(y-v)*5/len, dy=(u-x)*5/len;
      return <line key={a+"-"+b} className="pickBond" data-bond={pairKey(a,b)} x1={x+dx} y1={y+dy} x2={u+dx} y2={v+dy}
        stroke="#527179" strokeWidth={2.4} opacity={order} strokeDasharray={order<.999?"4 3":undefined}/>;
    })}
    {contacts && <g>{near.map((b,i)=>line(b,i,"#cd3838",2,"3 3"))}</g>}
    <defs>{["good","poor"].map((kind,i)=><marker key={kind} id={marker+kind} viewBox="0 0 8 8" refX="7" refY="4" markerWidth="5" markerHeight="5" orient="auto"><path d="M0 0 L8 4 L0 8 Z" fill={i?"#ab312e":"#08796b"}/></marker>)}</defs>
    {point?.arrows?.map(([from,to],i)=>{
      const a=project(from), b=project(to);
      return <line key={i} x1={a[0]} y1={a[1]} x2={b[0]} y2={b[1]} stroke="#08796b" strokeWidth="2" markerEnd={`url(#${marker}good)`}/>;
    })}
    {[...bonds,...partial].map(([a,b])=><line key={pairKey(a,b)} data-bond={pairKey(a,b)} className="pickBond"
      x1={points[a][0]} y1={points[a][1]} x2={points[b][0]} y2={points[b][1]} stroke="transparent" strokeWidth="10"/>)}
    {order.map(i=><g key={i} data-atom={i} style={{cursor:"pointer"}}><circle cx={points[i][0]} cy={points[i][1]} r={atoms[i]==="H"?4:10} fill={elementColor(atoms[i])}/>{atoms[i]!=="H"&&<text x={points[i][0]} y={points[i][1]+4} textAnchor="middle" fontSize="11" fill="white">{atoms[i]}</text>}</g>)}
    {highlighted?.map(i=><circle key={i} cx={points[i][0]} cy={points[i][1]} r={atoms[i]==="H"?7:14} fill="none" stroke="#6749a9" strokeWidth="3" pointerEvents="none"/>)}
    {[[sites?.["leaving group"],"Leaving group"],[sites?.nucleophile,"Nucleophile"]].filter(([i])=>i!=null).map(([i,label])=>
      <g key={label} pointerEvents="none"><circle cx={points[i][0]} cy={points[i][1]} r="12" fill="none" stroke={label==="Leaving group"?"#a25829":"#08796b"} strokeWidth="2"/>
        <text x={points[i][0]} y={points[i][1]+24} textAnchor="middle" className="transferLabel">{label}</text></g>)}
    {sites?.base!==undefined && [[sites.target,"β-H"],[sites.base,"Base"]].map(([i,label])=><g key={label} pointerEvents="none">
      <circle cx={points[i][0]} cy={points[i][1]} r={label==="β-H"?6:12} fill="none" stroke="#ab5300" strokeWidth="2"/>
      <text x={points[i][0]+7} y={points[i][1]-8} className="transferLabel">{label}</text></g>)}
    {point && <text x={points[point.center][0]+10} y={points[point.center][1]-10} fontWeight="bold">{point.label}</text>}
    {point?.approaches?.map((path,i)=>{
      const [x1,y1]=project(path.start),[x2,y2]=project(path.stop);
      const line={x1,y1,x2,y2};
      return <g key={path.label} data-approach={i} role="button" tabIndex={0} aria-label={"Try approach: "+path.label}
        onClick={()=>onTrial(i)} onKeyDown={e=>{if(["Enter"," "].includes(e.key)){e.preventDefault();onTrial(i);}}}>
        <title>{path.label}</title><line {...line} stroke="transparent" strokeWidth="14"/>
        <line {...line} stroke="#ab312e" strokeWidth="2.6" strokeDasharray="5 2" markerEnd={`url(#${marker}poor)`}/>
      </g>;
    })}
    {approach && <g pointerEvents="none">
      {approach.blocker!=null && <circle ref={clash} cx={points[approach.blocker][0]} cy={points[approach.blocker][1]}
        r={scale*.95} fill="#d85d58" fillOpacity=".3" stroke="#ab312e" opacity="0"/>}
      <g ref={ghost}><circle r="10" fill="#fff5f0" stroke="#ab312e" strokeWidth="2"/><text textAnchor="middle" y="4" fontSize="10">Nu</text></g>
    </g>}
  </svg></ModelBoard>;
}

function ProtonTransfer({frame,sites,linked}){
  const h=sites.target,base=sites.base;
  const weight=other=>{
    const connects=([a,b])=>(a===h&&b===other)||(a===other&&b===h);
    return frame[2].some(connects)?1:frame[3].find(connects)?.[2]??0;
  };
  const accepted=weight(base);
  return <div className="protonTransfer"><strong>β-H transfer</strong>
    <label>Cβ–H <meter min="0" max="1" value={weight(sites["beta carbon"])}/></label>
    <label>Base–H <meter min="0" max="1" value={accepted}/></label>
    <span>{linked(accepted===1?"The conjugate acid holds the β-hydrogen.":accepted===0?"The β-hydrogen is bonded to carbon.":"The base accepts the β-hydrogen as the C–H bond breaks.")}</span></div>;
}

function ReactionAnalysis({result}){
  const [detail,showDetail]=useState(null);
  const scores=Object.entries(result.scores);
  return <div className="reactionAnalysis">
    {scores.length>0 && <>
      <h2>Mechanism estimates</h2>
      <div className="scores">{scores.map(([name,score])=>
        <button key={name} type="button" className="percentButton" aria-expanded={detail===name}
          onClick={()=>showDetail(detail===name?null:name)}><small>{name}</small><strong>{score}%</strong></button>)}</div>
      <small>Select a percentage to see why. These are relative model weights. Only experiments can establish product proportions. Different mechanisms can yield the same product.</small>
      {detail && result.explanations[detail] && <aside className="teachingPoint" role="status"><strong>Why {detail} ranks here</strong><p>{result.explanations[detail]}</p></aside>}
    </>}
    <p>{result.context}</p>
    {result.rates && <div>
      <h3>Substitution rate trends</h3>
      <p><b>SN1 · {result.rates.sn1Trend}</b> — {result.rates.ion} Rate ∝ [substrate].</p>
      <p><b>SN2 · {result.rates.sn2Trend}</b> — {result.rates.attack} Rate ∝ [substrate][nucleophile].</p>
      <small>Structural trends compare substrates under otherwise similar conditions. Absolute rates require experimental rate constants.</small>
    </div>}
    {result.uncertainties.length>0 && <details><summary>What is uncertain for this substrate?</summary><ul>{result.uncertainties.map(note=><li key={note}>{note}</li>)}</ul></details>}
  </div>;
}

function Results({result,embedded=true}){
  const [index,select]=useState(0), [view,setView]=useState("3D"), [t,seek]=useState(0), [playing,play]=useState(false);
  const [clouds,setClouds]=useState(true),[contacts,setContacts]=useState(true);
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
  const geometry=useMemo(()=>inspection!==null && catalog && frame?bondFrame(catalog,frame):null,[inspection,catalog,frame]);
  function inspectPair(pair){
    const i=pair ? catalog.indices.get(pairKey(...pair)) : 0;
    if(i!==undefined){play(false);inspect(i);}
  }
  function closeInspector(){play(false);inspect(null);}
  const point=row?.teachingPoints?.find(p=>p.frame===t);
  const [attempt,setAttempt]=useState(null);
  const trial=point && attempt?.point===point?attempt:null;
  const approach=point?.approaches?.[trial?.index];
  function tryApproach(index){play(false);setAttempt({point,index});}
  function setTime(value){setAttempt(null);seek(value);}
  function selectPathway(next){
    play(false);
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
    inspect(null);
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
    if(!immersive && inspection===null)openCamera();
    if(t===100)seek(0);
    play(!playing);
  }
  const structures = row && <div className="pair">{[[result.reactant,"Reactant"],[row.image,"Product"]].map(([src,label])=><figure key={label}><img src={src} alt={label+" bond-line structure"}/><figcaption>{label}</figcaption></figure>)}</div>;
  const timeline=<div className="timeline"><button onClick={togglePlayback}>{playing?"Pause":point?"Continue":"Play"}</button><input aria-label="Mechanism timeline" type="range" min="0" max="100" value={t} onChange={e=>{play(false);setTime(Number(e.target.value))}}/><output>{t}%</output></div>;
  const transition=row?.family==="SN2"?row.teachingPoints?.[0]:null;
  const inspector=geometry && <BondInspector geometry={geometry} initialBond={inspection} onClose={closeInspector} timeline={<>{timeline}
    {transition && <button disabled={t===transition.frame} onClick={()=>{play(false);seek(transition.frame);}}>Jump to transition state</button>}
    {caption}</>}/>;
  const controls = <>
    {timeline}
    {row?.aromaticStrokes?.length>0 && <small>{aromaticCaption}</small>}
    <div className="mechanismTools">
    {point?.approaches?.length>0?<div className="angleTrials">
      <small>Green arrows show productive alignment. Select a dashed red arrow to try a disfavored approach.</small>
      <div>{point.approaches.map((path,i)=><button type="button" key={path.label} onClick={()=>tryApproach(i)}
        aria-pressed={trial?.index===i}>{path.label}</button>)}</div>
      {approach && <p role="status"><b>{approach.label}.</b> {linked(approach.reason)} <small>The outlined donor shows the trial.</small></p>}
    </div>:row?.teachingPoints?.some(p=>p.approaches?.length) && <div><button type="button"
      onClick={()=>{const points=row.teachingPoints.filter(p=>p.approaches?.length);play(false);setTime((points.find(p=>p.frame>=t)??points[points.length-1]).frame);}}>Explore attack angles</button></div>}
    {frame && row.cameraAtoms?.base!==undefined && <ProtonTransfer frame={frame} sites={row.cameraAtoms} linked={linked}/>}
    <button onClick={()=>inspectPair(null)}>{transition?"Compare SN2 overlaps":"Inspect bond orbitals"}</button>
    {!immersive && row?.hasBenzene && <Resonance/>}
    <div className="checks"><label><input type="checkbox" checked={clouds} onChange={e=>setClouds(e.target.checked)}/> Electron clouds</label><label><input type="checkbox" checked={contacts} onChange={e=>setContacts(e.target.checked)}/> Close contacts</label></div>
    </div>
  </>;
  return <>{row ? <div className="mechanismView" ref={viewer} role="region" aria-label="Molecular view" tabIndex={-1}>
    <div className="mechanismHeader">
      <h2>Molecular view</h2>
      <div className="viewSwitch">{["2D","3D"].map(v=><button key={v} type="button" aria-pressed={view===v} onClick={()=>{setView(v);play(false)}}>{v}</button>)}</div>
    </div>
    <label className="pathwayPicker">Predicted pathway<select value={index} onChange={e=>selectPathway(Number(e.target.value))}>
      {result.rows.map((r,i)=><option key={i} value={i}>{r.path} → <MoleculeName structure={r.smiles}/>{r.productRank?" · "+r.productRank:""}</option>)}
    </select></label>
    {row.hasBenzene && (view==="2D" || !frame) && <Resonance/>}
    {view==="2D"?structures:frame?<><div className="mechanismCanvas">
      <Model point={point} onPick={openCamera} onBond={inspectPair} onTrial={tryApproach} trial={trial} frame={frame} radii={row.radii} clouds={clouds} contacts={contacts} aromaticStrokes={row.aromaticStrokes} sites={row.cameraAtoms} highlighted={highlighted}/>
      <FullscreenButton onClick={()=>openCamera()}/>
    </div>
    {controls}
    <dialog ref={dialog} className="cinema" onCancel={closeCamera} aria-label="Fullscreen mechanism viewer">
      {immersive && <div className="cinemaLayout">
        <div className="toolbar"><h2>{row.path}</h2><button onClick={closeCamera}>Exit fullscreen</button></div>
        {row.hasBenzene && <Resonance/>}
        <AtomCamera initialEye={initialEye} row={row} t={t} clouds={clouds} contacts={contacts} onBond={inspectPair} onTrial={tryApproach} trial={trial} highlighted={highlighted}/>
        {controls}{caption}{inspector}
      </div>}
    </dialog>{!immersive && inspector}
    {caption}<small>Drag to rotate. Click an atom for its viewpoint or a bond to inspect its overlap. Blue halos represent approximate cloud extent. Red lines indicate possible steric repulsion. Time is illustrative.</small></>:<>{structures}<p>{row.geometryNote || "3D coordinates are unavailable for this pathway."} Its reactant and product are shown in 2D.</p></>}
    <footer><span><MoleculeName structure={row.smiles}/></span><a href={row.image} download="product.svg">Save product image</a></footer>
    {result.rows.some(r=>r.productRank) && <section className="productComparison" aria-label="Product selectivity">
      {result.rows.map((r,i)=>r.productRank && <details key={r.path+r.smiles} open={r.productRank==="Predicted major"}>
        <summary>{r.productRank} within {r.family} · <MoleculeName structure={r.smiles}/><img className="productThumb" src={r.image} alt="Compact product structure"/></summary><img src={r.image} alt="Product structure"/><p>{r.rankReason}</p>
        <button onClick={()=>{selectPathway(i);viewer.current.focus({preventScroll:true});viewer.current.scrollIntoView({block:"start"});}}>Explore this product</button>
      </details>)}</section>}
    {new Set(result.rows.map(r=>r.smiles)).size>1 && !result.rows.some(r=>r.productRank) && <p>Several products are possible. Their major/minor order is unresolved under these conditions.</p>}
    </div>:<p role="status">No products predicted for these inputs.</p>}
    {embedded && <ReactionAnalysis result={result}/>}</>;
}

const isomerTopics=[{id:"stereochemistry",name:"Stereochemistry"},{id:"structural-isomerism",name:"Structural isomerism"},{id:"polarimetry",name:"Optical rotation"}];
const destinations=[...workspaces,...isomerTopics];

export default function Page(){
  const [form,setForm]=useState(initial),[result,setResult]=useState(null),[error,setError]=useState(""),[busy,setBusy]=useState(false);
  const [mode,setMode]=useState("home"),[visited,visit]=useState(false);
  const [builderFromPredictor,setBuilderFromPredictor]=useState(false);
  useEffect(()=>{
    const read=event=>{
      const id=window.location.hash.slice(1);
      const destination=destinations.some(w=>w.id===id)?id:"home";
      setBuilderFromPredictor(destination==="molecule-builder" && Boolean(event?.oldURL) && new URL(event.oldURL).hash==="#substitution-elimination");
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
  const [routeInput,setRouteInput]=useState(null),[tautomer,setTautomer]=useState(null),[libraryQuery,setLibraryQuery]=useState({});
  const [predictorLibrary,setPredictorLibrary]=useState(null);
  const [plannerVisited,visitPlanner]=useState(false);
  useEffect(()=>{if(mode==="organic-synthesis")visitPlanner(true);},[mode]);
  function openBuilder(destination){setBuildSlot(destination);navigate("molecule-builder");}
  function sendBuilt(destination,smiles,name){
    const [workspace,slot]=destination.split(":");
    if(workspace==="substitution-elimination"){
      if(slot==="library")setPredictorLibrary({smiles});
      else setForm(prev=>({...prev,substrate:smiles,generatedSubstrate:true}));
      setResult(null);setError("");
    }
    if(workspace==="organic-synthesis")setRouteInput({slot,smiles});
    if(workspace==="stereochemistry")setStructure(slot,smiles,true);
    if(workspace==="structural-isomerism")setTautomer(smiles);
    if(workspace==="molecule-search")setLibraryQuery(name && !/unavailable|looking|fetching/i.test(name)?{initialQuery:name}:{initialStructure:smiles});
    setBuildSlot(null);navigate(workspace);
  }
  function fromBuilder(substrate,reaction){
    setForm({...form,substrate,reaction,generatedSubstrate:true}); setError("");setResult(null);navigate("substitution-elimination");
  }
  async function predict(e){
    e.preventDefault();setBusy(true);setError("");setResult(null);
    try{const response=await fetch("/api/predict",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(form)});
      const data=await response.json();if(!response.ok)throw Error(data.error||"Prediction failed.");setResult(data);
    }catch(e){setError(e.message)}finally{setBusy(false)}
  }
  const bromoethane=["ccbr","bromoethane"].includes(form.substrate.trim().toLowerCase());
  const donorLabel=form.reaction?.startsWith("E")?"Base":"Nucleophile";
  const conditionLabels={nucleophile:donorLabel,strength:donorLabel+" strength",solvent:"Solvent",temperature:"Temperature"};
  const labTitles={"molecule-builder":"Structure editor","substitution-elimination":"Reaction predictor","molecule-search":"Chemical library"};
  return <>{mode==="home" && <BenzeneHome/>}{visited && <main hidden={mode==="home"} className="workspace studio" data-lab={isomerTopic}><header className="masthead"><strong><a className="workspaceHome" href="#home" aria-label="Chemtat home"><b>Ct</b> Chemtat</a></strong>
    <nav className="workModes" aria-label="Workspace">{workspaces.map(w=><button key={w.id} aria-pressed={mode===w.id || (w.id==="isomerism" && isomerism)} onClick={()=>navigate(w.id)}>{w.name}</button>)}</nav></header>
  {labTitles[mode] && <div className="workspaceTitle labTitle">
    <h1>{destinations.find(w=>w.id===mode)?.name}</h1>
    <span><Glyph name={mode==="molecule-builder"?"cube":"ring"}/>{labTitles[mode]}</span>
    {mode!=="molecule-builder" && <button type="button" onClick={()=>openBuilder(mode==="molecule-search"?mode:mode+":substrate")}>Build molecule</button>}
  </div>}
  {mode==="molecule-search" && <ChemicalLibrary standalone {...libraryQuery} build={()=>openBuilder("molecule-search")}/>}
  {isomerism && <><div className="workspaceTitle"><h1>Isomerism</h1><nav className="isomerChoices" aria-label="Isomerism topics">{isomerTopics.map(({id,name})=><a key={id} href={"#"+id} aria-current={isomerTopic===id?"page":undefined}>{name}</a>)}</nav></div>
    {mode==="structural-isomerism" && <StructuralIsomers key={tautomer} initial={tautomer??undefined} build={()=>openBuilder("structural-isomerism")}/>}</>}
  {isomerTopic==="stereochemistry" && <StereoCompare values={pair} change={setStructure} build={k=>openBuilder("stereochemistry:"+k)}/>}
  {mode==="polarimetry" && <StereoDemo/>}
  {(mode==="organic-synthesis" || plannerVisited) && <div hidden={mode!=="organic-synthesis"}><RoutePlanner MechanismViewer={Results} built={routeInput} build={slot=>openBuilder("organic-synthesis:"+slot)}/></div>}
  <div hidden={mode!=="molecule-builder"}><Builder useMolecule={builderFromPredictor?fromBuilder:undefined} requestedDestination={buildSlot} sendToWorkspace={sendBuilt}/></div>
  <div hidden={mode!=="substitution-elimination"}><div className="predictorGrid">
  {result && <button type="button" className="primary newPrediction" onClick={()=>setResult(null)}>Predict new reaction</button>}
  <div className="predictorConditions" hidden={!!result}>
  <form onSubmit={predict}>
  <h2>Reaction conditions</h2>
  <MoleculeInput label="Substrate" placeholder="IUPAC name or SMILES" onBuild={()=>openBuilder("substitution-elimination:substrate")} generated={form.generatedSubstrate} required maxLength={160} value={form.substrate} onChange={e=>setForm({...form,substrate:e.target.value,generatedSubstrate:false})}/>
  <label>Reaction<select value={form.reaction||"Compare pathways"} onChange={e=>setForm({...form,reaction:e.target.value})}>{["Compare pathways","SN1","SN2","E1","E2"].map(v=><option key={v}>{v}</option>)}</select></label>
  {Object.entries(options).map(([key,values])=><label key={key}>{conditionLabels[key]}
    <select value={form[key]} onChange={e=>setForm({...form,...(key==="nucleophile"?{nucleophileSmiles:undefined}:{}),[key]:e.target.value})}>
      {key==="nucleophile" && form.nucleophileSmiles && !values.includes(form.nucleophile) && <option>{form.nucleophile}</option>}
      {values.map(v=><option key={v}>{v}</option>)}
    </select>
  </label>)}
  <button className="primary" disabled={busy}>{busy?"Predicting…":"Predict reaction →"}</button></form>
  {mode==="substitution-elimination" && <details className="workspaceLibrary" open={predictorLibrary?true:undefined}><summary>Search the chemical library</summary>
    <ChemicalLibrary built={predictorLibrary} build={()=>openBuilder("substitution-elimination:library")} actions={entry=>entry.smiles && <div className="libraryActions"><button type="button" onClick={()=>fromBuilder(entry.smiles,"Compare pathways")}>Use as predictor substrate</button>
      <button type="button" disabled={!entry.donor} onClick={()=>{setForm({...form,nucleophile:entry.name,nucleophileSmiles:entry.smiles});setResult(null);setError("");navigate("substitution-elimination");}}>Use as nucleophile</button>
      {!entry.donor && <small>No single supported donor site in this structure.</small>}</div>}/>
  </details>}
  </div>
  <section className="analysis" aria-busy={busy}>{error?<p role="alert">{error}</p>:result?<Results result={result} embedded={false}/>:<><h2>Reaction scheme</h2><div className="scheme">
      <figure>{bromoethane?<img src="/bromoethane.svg" alt="Bromoethane bond-line structure"/>:<span>{form.generatedSubstrate?<MoleculeName structure={form.substrate}/>:form.substrate||"—"}</span>}<figcaption>{bromoethane?"Bromoethane":"Substrate"}</figcaption></figure>
      <div className="reactionArrow"><span>{form.nucleophile}</span><i aria-hidden="true"/><small>{form.solvent}</small></div>
      <span className="pendingProduct">Product</span></div>
      <p role="status" className="schemeNote">{busy?"Generating structures and mechanism frames…":"Run the prediction to see products and explore the mechanism in 3D."}</p></>}</section>
  {result && <ReactionAnalysis result={result}/>}
  </div></div></main>}</>;
}
