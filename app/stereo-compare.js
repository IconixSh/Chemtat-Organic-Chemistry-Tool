"use client";
import {MoleculeInput,MoleculeName} from "./molecule-name";
import {useState} from "react";

import PairView from "./isomer-pair";

export default function StereoCompare({values,change,build}){
  const [result,setResult]=useState(null),[busy,setBusy]=useState(false);
  async function check(e,input=values){
    e.preventDefault();setBusy(true);setResult(null);
    try{
      const response=await fetch("/api/stereo",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(input)});
      setResult(await response.json());
    }catch{setResult({error:"The comparison service is unavailable."});}
    finally{setBusy(false);}
  }
  return <section><h2>Compare stereoisomers in 3D</h2><form onSubmit={check}><fieldset disabled={busy}>
    {["a","b"].map(k=><div key={k}><label>Molecule {k.toUpperCase()}{k==="b"?" (optional)":""}<MoleculeInput generated={values.generated?.[k]} required={k==="a"} maxLength={160}
      placeholder="IUPAC name or isomeric SMILES" value={values[k]} onChange={e=>{setResult(null);change(k,e.target.value);}}/></label>
      <button type="button" onClick={()=>build(k)}>Build molecule {k.toUpperCase()}</button></div>)}
    <button>{busy?"Comparing…":"Compare or find mirror image"}</button>
    <div aria-label="Examples">{[
      ["Enantiomers · butan-2-ol","C[C@H](O)CC","C[C@@H](O)CC"],
      ["Diastereomers · 2,3-dichlorobutane","C[C@H](Cl)[C@H](Cl)C","C[C@H](Cl)[C@@H](Cl)C"],
      ["Cis/trans · but-2-ene","C/C=C/C","C/C=C\\C"],
      ["Conformers · anti/gauche butane","CCCC","CCCC","conformer"]
    ].map(([label,a,b,mode])=><button type="button" key={label} onClick={e=>{
      change("a",a,true);change("b",b,true);check(e,{a,b,mode});
    }}>{label}</button>)}</div>
    </fieldset></form>
    {result?.error && <p role="alert">{result.error}</p>}
    {result?.reason && <><p role="status"><strong>{result.reason}</strong></p>
      {(result.b || result.a.mirror) && <p><strong>Molecule B</strong> · <MoleculeName structure={result.b?.smiles??result.a.mirror}/></p>}
      {result.models && <PairView models={result.models}/>}
      {result.modelError && <p role="status">{result.modelError}</p>}
      <details><summary>Bond-line structures and configurations</summary><div className="routeStructures">{["a","b"].map(k=>result[k] && <figure key={k}><img src={result[k].image} alt={"Structure "+k.toUpperCase()}/>
        <figcaption>{k.toUpperCase()} · {result[k].centers.join(", ")||"No tetrahedral centres"}</figcaption></figure>)}
        {!result.b && result.a.mirror && <figure><img src={result.a.mirrorImage} alt="Mirror image of molecule A"/><figcaption>Mirror of A</figcaption></figure>}</div></details>
      {["a","b"].map(k=>result[k]?.choices.length>0 && <div key={k}><p>Possible configurations for {k.toUpperCase()} (up to eight)</p>
        {result[k].choices.map(s=><button key={s} onClick={()=>{change(k,s,true);setResult(null);}}><MoleculeName structure={s}/></button>)}</div>)}
      {!result.b && result.a.mirror && result.a.mirror!==result.a.smiles && <button onClick={()=>{change("b",result.a.mirror,true);setResult(null);}}>Use mirror image as B</button>}
    </>}
    <small>Scope: tetrahedral stereochemistry and alkene geometry. Axial, helical and conformational chirality require separate analysis.</small>
  </section>;
}
