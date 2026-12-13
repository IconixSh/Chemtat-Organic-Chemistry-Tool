"use client";
import {useEffect,useId,useState} from "react";

const cache=new Map(), pending=new Map(), queue=[];
let running=false;
async function flush(){
  if(running)return;
  running=true;
  try{
    while(queue.length){
      const structures=queue.splice(0,8);
      let names={};
      try{
        const res=await fetch("/api/molecule-names",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify({structures})});
        if(res.ok)names=await res.json();
      }catch{/* The molecular graph remains usable offline. */}
      for(const s of structures){
        if(names[s]){
          if(cache.size>=512)cache.delete(cache.keys().next().value);
          cache.set(s,names[s]);
        }
        pending.get(s).resolve(names[s]||null);
        pending.delete(s);
      }
    }
  }finally{running=false;}
}
export function resolveName(s){
  if(cache.has(s))return Promise.resolve(cache.get(s));
  if(!pending.has(s)){
    let resolve;
    const promise=new Promise(done=>{resolve=done;});
    pending.set(s,{promise,resolve});queue.push(s);queueMicrotask(flush);
  }
  return pending.get(s).promise;
}
function useName(s){
  const [result,setResult]=useState(null);
  useEffect(()=>{
    if(!s)return;
    let active=true;
    resolveName(s).then(name=>{if(active)setResult({s,name});});
    return ()=>{active=false;};
  },[s]);
  return cache.get(s)??(result?.s===s?result.name:undefined);
}
export function MoleculeName({structure,fallback}){
  const name=useName(structure);
  return name??(name===null?(fallback??"IUPAC name unavailable"):"Finding IUPAC name…");
}
export function MoleculeNames({structures}){
  if(!structures.length)return "Structures unavailable";
  return structures.map((s,i)=><span key={i}>{i>0?" · ":""}<MoleculeName structure={s}/></span>);
}
export function MoleculeInput({generated,value,placeholder,label,onBuild,...props}){
  const name=useName(generated?value:null);
  const id=useId();
  const input=<input id={id} {...props} value={generated?(name??""):value}
    required={props.required && !(generated && value)}
    placeholder={generated && value?(name===null?"Structure selected · name unavailable":"Finding IUPAC name…"):placeholder}/>;
  if(!label)return input;
  return <div className="moleculeField"><label htmlFor={id}>{label}</label>
    <div className="moleculeFieldControl">{input}
      {onBuild && <button type="button" className="fieldBuilder" onClick={onBuild}>Build molecule</button>}
    </div></div>;
}
