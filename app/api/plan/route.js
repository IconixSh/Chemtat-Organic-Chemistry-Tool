import {runWorker} from "../worker";
import catalog from "../../reaction-catalog";

export const runtime="nodejs";

export async function POST(request){
  let data;
  try{
    data=await request.json();
    if(!data || !["reactant","target","partner"].every(k=>typeof (data[k]??"")==="string" && (data[k]??"").length<=160)
      || (data.reagents!==undefined && (!Array.isArray(data.reagents) || data.reagents.length>catalog.length))
      || (data.libraryReagents!==undefined && (!Array.isArray(data.libraryReagents) || data.libraryReagents.length>20 || data.libraryReagents.some(r=>!r || typeof r.name!=="string" || r.name.length>300 || typeof r.smiles!=="string" || r.smiles.length>512)))
      || (data.libraryReagent!=null && (typeof data.libraryReagent.name!=="string" || data.libraryReagent.name.length>300 || typeof data.libraryReagent.smiles!=="string" || data.libraryReagent.smiles.length>512)))throw Error();
  }catch{
    return Response.json({error:"Check the molecule names and selected reagents."},{status:400});
  }
  if(data.mode==="retro")return Response.json({error:"Retrosynthesis is paused. Use the forward planner."},{status:400});
  return runWorker(data.mode==="precedent"?"route_precedent.py":"route_planner.py",data);
}
