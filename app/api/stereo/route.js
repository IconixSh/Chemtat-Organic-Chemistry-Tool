import {runWorker} from "../worker";
export async function POST(request){
  const data=await request.json().catch(()=>null);
  if(data?.mode==="draw-isomers"){
    if(!Array.isArray(data.structures) || !data.structures.length || data.structures.length>6 ||
       data.structures.some(s=>typeof s!=="string" || !s.length || s.length>1024))
      return Response.json({error:"Invalid structure page."},{status:400});
    return runWorker("stereo_compare.py",data);
  }
  if(!data || ["a","b"].some(k=>typeof data[k]!=="string" || data[k].length>160))
    return Response.json({error:"Enter a name or SMILES for each structure."},{status:400});
  return runWorker("stereo_compare.py",data);
}
