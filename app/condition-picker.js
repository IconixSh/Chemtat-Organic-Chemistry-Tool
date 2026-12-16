"use client";
import {useRef,useState} from "react";
import catalog from "./reaction-catalog";
import components from "../reagent_components.json";

const individual=Object.entries(components).map(([formula,[name]])=>({id:"component:"+formula,name,formula}));
function parts(condition){
  const tokens=(condition.reagentFormula??"").replace("BH₃·THF","BH₃ / THF").split(/\s*(?:→|\/|,)\s*/);
  if(/dry ether/i.test(condition.reagent))tokens.push("(C₂H₅)₂O");
  return individual.filter(r=>tokens.includes(r.formula));
}
function normalize(text){
  return text.normalize("NFKC").toLowerCase().replace(/[^a-z0-9]+/g," ").trim();
}
const choices=[...individual,...catalog.map(c=>({id:c.id,name:c.reagent,formula:c.reagentFormula??"",parts:parts(c),titles:c.rules?.map(r=>r.title).join(" ")??""}))];
export function conditionSummary(ids){
  return ids.map(id=>choices.find(item=>item.id===id)?.name??id).join(" + ") || "No reagents selected";
}
export function SelectedReagent({name,onRemove}){
  return <span className="selectedReagent"><strong>{name}</strong>
    <button type="button" aria-label={"Remove "+name} title={"Remove "+name} onClick={onRemove}>×</button>
  </span>;
}

export default function ConditionPicker({value,onChange,autoFocus=false}){
  const [query,search]=useState(""),[page,setPage]=useState(0);
  const [open,setOpen]=useState(false);
  const input=useRef(null);
  const selected=value.map(id=>choices.find(x=>x.id===id));
  const term=normalize(query);
  const matches=term?choices.filter(x=>normalize([x.name,x.formula,x.titles,...(x.parts??[]).map(p=>p.name)].join(" ")).includes(term)):[];
  const size=6;
  function select(item){onChange([...value,item.id]);search("");setPage(0);input.current?.focus();}
  return <div className="conditionPicker">
    <div className="conditionSearch" onBlur={e=>{if(!e.currentTarget.contains(e.relatedTarget))setOpen(false);}}
      onKeyDown={e=>{if(e.key==="Escape"){e.preventDefault();input.current.focus();setOpen(false);}}}>
    <label>Search reagent conditions<input ref={input} autoFocus={autoFocus} type="search" value={query} placeholder="e.g. magnesium, acetaldehyde, NaOH"
      onFocus={()=>setOpen(true)} onClick={()=>setOpen(true)}
      onChange={e=>{search(e.target.value);setPage(0);setOpen(true);}}/></label>
    {term && open && <div className="conditionMatches" onMouseDown={e=>e.preventDefault()}><ul key={page}>{matches.slice(page*size,(page+1)*size).map(item=><li key={item.id}>
      <button type="button" onClick={()=>select(item)}>{item.name} <small>{item.parts?"Condition":"Individual"} · {item.formula}</small></button>
    </li>)}</ul>{!matches.length && <p role="status">No matching reagent or condition.</p>}
    {matches.length>size && <div><button type="button" disabled={!page} onClick={()=>setPage(page-1)}>Previous</button>
      <span> {page+1} / {Math.ceil(matches.length/size)} </span>
      <button type="button" disabled={(page+1)*size>=matches.length} onClick={()=>setPage(page+1)}>Next</button></div>}</div>}
    </div>
    {selected.length>0 && <ol aria-label="Selected reagents">{selected.map((item,i)=><li key={i}>
      <SelectedReagent name={item.name} onRemove={()=>onChange(value.filter((_,index)=>index!==i))}/>
      {item.parts?.length>1 && <details><summary>Use one component instead</summary><div className="libraryActions">
        {item.parts.map(p=><button type="button" key={p.id} onClick={()=>onChange(value.map((id,index)=>index===i?p.id:id))}>{p.name}</button>)}</div></details>}
    </li>)}</ol>}
  </div>;
}
