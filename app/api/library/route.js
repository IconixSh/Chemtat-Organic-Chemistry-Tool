import {runWorker} from "../worker";

export const runtime="nodejs";
const cache=new Map(), pending=new Map();
let nextNameSearch=0;

async function load(key,data){
  // All PubChem name requests from this server share its request budget.
  if(data.query && data.mode==="name"){
    const now=Date.now(), slot=Math.max(nextNameSearch,now);
    if(slot-now>2500)return {status:429,body:{error:"Search is busy. Try again in a moment."}};
    nextNameSearch=slot+250;
    if(slot>now)await new Promise(resolve=>setTimeout(resolve,slot-now));
  }
  const response=await runWorker("chemical_library.py",data);
  const body=await response.json();
  if(response.ok && !body.warnings?.length){
    if(cache.size>=256)cache.delete(cache.keys().next().value);
    cache.set(key,{body,until:Date.now()+3600000});
  }
  return {body,status:response.status};
}

export async function GET(request){
  const params=new URL(request.url).searchParams;
  const query=(params.get("q")??"").trim(),mode=params.get("mode")??"name";
  if(query.length>100 || !["name","role"].includes(mode) || params.has("smiles"))
    return Response.json({error:"Invalid library query."},{status:400});
  const data={query,mode};
  const key=JSON.stringify(data),cached=cache.get(key);
  if(cached?.until>Date.now())return Response.json(cached.body);
  if(!pending.has(key)){
    if(pending.size>=16)return Response.json({error:"Search is busy. Try again shortly."},{status:429});
    pending.set(key,load(key,data).finally(()=>pending.delete(key)));
  }
  const {body,status}=await pending.get(key);
  return Response.json(body,{status});
}
