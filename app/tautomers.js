"use client";
import {MoleculeInput,MoleculeName} from "./molecule-name";
import {useState} from "react";

export default function Tautomers({initial="CC(C)=O",build}){
  const [generated,setGenerated]=useState(true);
  const [value,setValue]=useState(initial),[result,show]=useState(null),[busy,wait]=useState(false);
  async function find(input){
    wait(true);show(null);
    try{
      const res=await fetch("/api/stereo",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify({a:input,b:"",mode:"tautomers"})});
      show(await res.json());
    }catch{show({error:"Could not load the tautomer comparison."});}
    finally{wait(false);}
  }
  return <section><h2>Tautomers</h2><p>In keto–enol tautomerism a proton changes sites and a double bond shifts. Propanone and its enol share a molecular formula but differ in connectivity.</p>
    <form onSubmit={e=>{e.preventDefault();find(value);}}><fieldset disabled={busy}>
    <label>Molecule<MoleculeInput generated={generated} required maxLength={160} value={value} onChange={e=>{setGenerated(false);setValue(e.target.value);show(null)}}/></label>
    <button>Find tautomeric forms</button> <button type="button" onClick={build}>Build a molecule</button>
    <button type="button" onClick={()=>{setGenerated(true);setValue("CC(C)=O");find("CC(C)=O")}}>Try keto–enol propanone</button>
    </fieldset></form>{busy&&<p role="status">Finding structures…</p>}{result?.error&&<p role="alert">{result.error}</p>}
    {result?.forms&&<><p>{result.formula} · {result.forms.length===1?"Only one form found.":"Possible tautomeric forms. Relative abundance depends on the conditions."}</p>
    <div className="routeStructures">{result.forms.map(f=><figure key={f.smiles}><img src={f.image} alt="Tautomer structure"/><figcaption><MoleculeName structure={f.smiles}/></figcaption></figure>)}</div></>}</section>;
}
