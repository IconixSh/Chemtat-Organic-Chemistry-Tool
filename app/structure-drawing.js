"use client";
import {useEffect,useState} from "react";

export function SchemeStructure({src,pending=true,label,unsupported}){
  return <div className="schemeDrawing">
    {src?<><img src={src} alt={label+" bond-line structure"}/>
      {unsupported && <small>Preview only · choose a supported {label.toLowerCase()}</small>}</>:
      pending && <small>{src===undefined?"Drawing…":"Structure unavailable"}</small>}
  </div>;
}

// Cache drawings by the exact input. SMILES are case-sensitive.
const drawings=new Map();
export function LiveDrawing({value,label,immediate=false}){
  const key=value?.trim();
  const [resolved,setResolved]=useState(null);
  useEffect(()=>{
    if(!key || drawings.has(key))return;
    const controller=new AbortController();
    const timer=setTimeout(async()=>{
      let image=null;
      try{
        const response=await fetch("/api/plan",{method:"POST",headers:{"Content-Type":"application/json"},
          body:JSON.stringify({mode:"preview",reactant:key}),signal:controller.signal});
        if(response.ok)image=(await response.json()).image;
      }catch{ /* Show unavailable until the field changes. */ }
      if(controller.signal.aborted)return;
      if(image){
        if(drawings.size>=128)drawings.delete(drawings.keys().next().value);
        drawings.set(key,image);
      }
      setResolved({key,image});
    },immediate?0:260);
    return ()=>{clearTimeout(timer);controller.abort();};
  },[key,immediate]);
  if(!key)return null;
  const image=drawings.get(key)??(resolved?.key===key?resolved.image:undefined);
  return <SchemeStructure src={image} label={label}/>;
}
