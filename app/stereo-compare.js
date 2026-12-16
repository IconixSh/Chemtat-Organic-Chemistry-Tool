"use client";
import {MoleculeInput,MoleculeName} from "./molecule-name";
import {LiveDrawing} from "./structure-drawing";
import {useEffect,useState} from "react";

import PairView from "./isomer-pair";
import ResultHeader from "./result-header";

const meanings={
  Enantiomers:"Mirror images that cannot be placed on top of each other so that all their atoms line up.",
  Diastereomers:"The atoms are connected in the same order, but their 3D arrangements differ and are not mirror images.",
  "Cis/trans":"In but-2-ene, the two methyl groups lie on the same side of the double bond (cis) or on opposite sides (trans).",
  Conformers:"Different shapes of the same molecule made by rotating around a single bond."
};

const examples=[
  ["Enantiomers","butan-2-ol","C[C@H](O)CC","C[C@@H](O)CC"],
  ["Diastereomers","2,3-dichlorobutane","C[C@H](Cl)[C@H](Cl)C","C[C@H](Cl)[C@@H](Cl)C"],
  ["Cis/trans","but-2-ene","C/C=C/C","C/C=C\\C"],
  ["Conformers","anti/gauche butane","CCCC","CCCC","conformer"]
];

function Newman({angle}){
  return <svg aria-hidden="true" viewBox="-50 -50 100 100">
    <circle r="15" fill="none" stroke="currentColor" strokeWidth="1.6"/>
    {[0,120,240,angle,angle+120,angle+240].map((degrees,i)=>
      <g key={i} transform={"rotate("+degrees+")"}>
        <path d={i<3?"M0 0V-27":"M0 -15V-27"} stroke="currentColor" strokeWidth="1.6"/>
        <text textAnchor="middle" fontSize="11" fill={i%3?"currentColor":"#08796f"}
          transform={"translate(0 -35) rotate("+(-degrees)+")"} y="4">{i%3?"H":"CH₃"}</text>
      </g>)}
  </svg>;
}

export default function StereoCompare({values,change,build}){
  const [result,setResult]=useState(null),[busy,setBusy]=useState(false);
  const [drawings,draw]=useState({});
  useEffect(()=>{
    const controller=new AbortController();
    const structures=examples.flatMap(([, ,a,b,mode])=>mode?[]:[a,b]);
    fetch("/api/stereo",{method:"POST",signal:controller.signal,headers:{"Content-Type":"application/json"},
      body:JSON.stringify({mode:"draw-isomers",structures})})
      .then(r=>r.json()).then(data=>{if(data.images)draw(data.images);})
      .catch(()=>{}); // The examples remain usable without thumbnails.
    return ()=>controller.abort();
  },[]);
  async function check(e,input=values){
    e.preventDefault();setBusy(true);setResult(null);
    try{
      const response=await fetch("/api/stereo",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(input)});
      setResult(await response.json());
    }catch{setResult({error:"The comparison service is unavailable."});}
    finally{setBusy(false);}
  }
  return <section className="isomerWorkspace">
    {!result?.reason && <form onSubmit={check}><fieldset disabled={busy}>
    <legend>Compare stereoisomers in 3D</legend>
    <div className="pairedInputs">
    {["a","b"].map(k=><div className="stereoInput" key={k}>
      <MoleculeInput label={"Molecule "+k.toUpperCase()+(k==="b"?" (optional)":"")} onBuild={build} onPlace={smiles=>{setResult(null);change(k,smiles,true);}} generated={values.generated?.[k]} required={k==="a"} maxLength={160}
        placeholder="IUPAC name or isomeric SMILES" value={values[k]} onChange={e=>{setResult(null);change(k,e.target.value);}}/>
      <LiveDrawing label={"Molecule "+k.toUpperCase()} value={values[k]} immediate={values.generated?.[k]}/>
    </div>)}
    </div>
    <button className="primary">{busy?"Comparing…":"Compare or find mirror image"}</button>
    <h3>Examples</h3><ul className="exampleChoices" aria-label="Examples">
    {examples.map(([label,name,a,b,mode])=><li key={label}><button type="button" onClick={e=>{
      change("a",a,true);change("b",b,true);check(e,{a,b,mode});
    }}><span><strong>{label}</strong><small>{name}</small></span>
    <span className="exampleMeaning">{meanings[label]}</span><span className="stereoSketches">
      {mode?<><Newman angle={180}/><Newman angle={60}/></>:[a,b].map(s=>drawings[s] && <img key={s} alt="" src={drawings[s]}/>)}
    </span></button></li>)}</ul>
    </fieldset></form>}
    {result?.error && <p role="alert">{result.error}</p>}
    {result?.reason && <>
      <ResultHeader title="3D comparison" action="Compare new molecules" onEdit={()=>setResult(null)}/>
      <div className={result.models?"stereoResult":undefined}><div>
      <p role="status"><strong>{result.reason}</strong></p>
      <p><strong>Molecule A</strong> · <MoleculeName structure={result.a.smiles}/></p>
      {(result.b || result.a.mirror) && <p><strong>Molecule B</strong> · <MoleculeName structure={result.b?.smiles??result.a.mirror}/></p>}
      {result.modelError && <p role="status">{result.modelError}</p>}
      <details><summary>Bond-line structures and configurations</summary><div className="routeStructures">{["a","b"].map(k=>result[k] && <figure key={k}><img src={result[k].image} alt={"Structure "+k.toUpperCase()}/>
        <figcaption>{k.toUpperCase()} · {result[k].centers.join(", ")||"No tetrahedral centres"}</figcaption></figure>)}
        {!result.b && result.a.mirror && <figure><img src={result.a.mirrorImage} alt="Mirror image of molecule A"/><figcaption>Mirror of A</figcaption></figure>}</div></details>
      {["a","b"].map(k=>result[k]?.choices.length>0 && <div key={k}><p>Possible configurations for {k.toUpperCase()} (up to eight)</p>
        {result[k].choices.map(s=><button key={s} onClick={()=>{change(k,s,true);setResult(null);}}><MoleculeName structure={s}/></button>)}</div>)}
      {!result.b && result.a.mirror && result.a.mirror!==result.a.smiles && <button onClick={()=>{change("b",result.a.mirror,true);setResult(null);}}>Use mirror image as B</button>}
      </div>{result.models && <PairView models={result.models}/>}</div>
    </>}
    <small>The comparison covers tetrahedral stereochemistry and alkene geometry. Axial, helical and conformational chirality require separate analysis.</small>
  </section>;
}
