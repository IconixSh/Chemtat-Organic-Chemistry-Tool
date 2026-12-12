import {runWorker} from "../worker";

export async function POST(request){
  const data=await request.json().catch(()=>null);
  if(!Array.isArray(data?.structures) || data.structures.length>8 ||
    data.structures.some(s=>typeof s!=="string" || !s.length || s.length>4096)){
    return Response.json({error:"Invalid naming request."},{status:400});
  }
  return runWorker("molecule_names.py",data);
}
