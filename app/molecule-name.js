"use client";
import {createContext,useContext,useEffect,useId,useSyncExternalStore} from "react";

const cache=new Map(), pending=new Map(), queue=[];
const listeners=new Set(),retryAfter=new Map();
const storageKey="chemtat.names.v2";
if(typeof window!=="undefined"){
  try{
    for(const [s,name] of JSON.parse(sessionStorage.getItem(storageKey)??"[]").slice(-512)){
      if(typeof s==="string" && typeof name==="string" && name)cache.set(s,name);
    }
  }catch{/* Storage may be disabled. */}
}
function subscribe(listener){
  listeners.add(listener);
  return ()=>listeners.delete(listener);
}
export function rememberNames(entries){
  let changed=false;
  for(const [s,name] of entries){
    if(!s || !name || cache.has(s))continue;
    if(cache.size>=512)cache.delete(cache.keys().next().value);
    cache.set(s,name);retryAfter.delete(s);changed=true;
  }
  if(changed){
    try{sessionStorage.setItem(storageKey,JSON.stringify([...cache]));}catch{/* Keep the in-memory cache. */}
    listeners.forEach(notify=>notify());
  }
}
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
      rememberNames(Object.entries(names));
      for(const s of structures){
        if(!cache.has(s)){
          if(retryAfter.size>=512)retryAfter.delete(retryAfter.keys().next().value);
          retryAfter.set(s,Date.now()+60000);
        }
        pending.get(s).resolve(cache.get(s)??null);
        pending.delete(s);
      }
      listeners.forEach(notify=>notify());
    }
  }finally{running=false;}
}
export function resolveName(s){
  if(cache.has(s))return Promise.resolve(cache.get(s));
  if(retryAfter.get(s)>Date.now())return Promise.resolve(null);
  if(!pending.has(s)){
    let resolve;
    const promise=new Promise(done=>{resolve=done;});
    pending.set(s,{promise,resolve});queue.push(s);queueMicrotask(flush);
  }
  return pending.get(s).promise;
}
function useName(s,readOnly=false){
  const name=useSyncExternalStore(subscribe,
    ()=>cache.get(s)??(retryAfter.has(s)?null:undefined),()=>undefined);
  useEffect(()=>{
    if(s && !readOnly)resolveName(s);
  },[s,readOnly]);
  return name;
}
export function MoleculeName({structure,fallback,readOnly=false}){
  const name=useName(structure,readOnly);
  return name??fallback??(name===null?"IUPAC name unavailable":"Finding IUPAC name…");
}
export function MoleculeNames({structures}){
  if(!structures.length)return "Structures unavailable";
  return structures.map((s,i)=><span key={i}>{i>0?" · ":""}<MoleculeName structure={s}/></span>);
}
export const MoleculePlacement=createContext(null);

export function MoleculeInput({onPlace,generated,value,placeholder,label,onBuild,fieldProps,displayName,...props}){
  const name=useName(generated?value:null);
  const id=useId();
  const placement=useContext(MoleculePlacement);
  const ready=Boolean(placement && onPlace);
  function place(event){
    event.preventDefault();
    event.stopPropagation();
    onPlace(placement.smiles);
    placement.clear();
  }
  const canBuild=!ready && onBuild && (!fieldProps || fieldProps["data-destination"]==="idle");
  const prompt=canBuild && !value;
  const input=<input id={id} {...props} readOnly={ready} data-place={ready || undefined}
    aria-describedby={ready?"placement-guide":undefined}
    onClick={ready?place:undefined}
    onKeyDown={ready?e=>{if(e.key==="Enter" || e.key===" ")place(e);}:undefined}
    value={generated?(name??displayName??""):value}
    required={props.required && !(generated && value)}
    placeholder={prompt?"":generated && value?(name===null?"Structure selected · name unavailable":"Finding IUPAC name…"):placeholder}/>;
  if(!label)return input;
  return <div className="moleculeField" {...fieldProps}><label htmlFor={id}>{label}</label>
    <div className="moleculeFieldControl">{input}
      {prompt && <span className="buildPrompt"><span>Enter an IUPAC name or</span>
        <button type="button" onClick={onBuild} aria-label={"Build a Molecule for "+label}>Build a Molecule</button>
      </span>}
    </div></div>;
}
