"use client";
import {useState} from "react";
import {workspaces} from "./benzene-home";

export default function SendMolecule({source,requestedDestination,sendToWorkspace,smiles,name,busy}){
  const [chosen,choose]=useState(null);
  const built=source==="molecule-builder";
  const action=built?"Use built molecule":"Use molecule";
  const destinations=workspaces.filter(w=>w.id!==source && w.id!=="named-reactions");
  const destination=chosen??requestedDestination??destinations[0].id;
  const arrowLabel=built?"Use built molecule in "+destinations.find(w=>w.id===destination)?.name:undefined;
  return <div className="sendMolecule">
    <label>{action} in<select value={destination}
      onChange={event=>choose(event.target.value)}>
      {destinations.map(w=><option key={w.id} value={w.id}>{w.name}</option>)}
    </select></label>
    <button type="button" className={built?"sendArrow":undefined} aria-label={arrowLabel} title={arrowLabel}
      disabled={busy || !smiles} onClick={()=>{
      sendToWorkspace(destination,smiles,name);
      choose(null);
    }}>{built?null:action}</button>
  </div>;
}
