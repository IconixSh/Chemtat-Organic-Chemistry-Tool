import {runWorker} from "../worker";

export const runtime = "nodejs";

export async function POST(request) {
  let data;
  try {
    data = await request.json();
    if(data?.nucleophileSmiles!=null && (typeof data.nucleophileSmiles!=="string" || data.nucleophileSmiles.length>512))throw Error();
    if(data?.mode==="scheme-preview"){
      if(data.assess && ["solvent","nucleophile"].some(key=>typeof data[key]!=="string" || data[key].length>160))throw Error();
      if(!data.fields || typeof data.fields!=="object" || Array.isArray(data.fields) ||
        Object.entries(data.fields).some(([key,value])=>!["substrate","donor","medium"].includes(key) ||
          typeof value!=="string" || !value.trim() || value.length>(key==="donor"?512:160)))throw Error();
      return runWorker("web_predict.py",data,15000);
    }
    if (["substrate","solvent","temperature","nucleophile"].some(
      key => typeof data?.[key] !== "string" || data[key].length > 160
    )) throw Error();
  } catch {
    return Response.json({error: "Check the reaction inputs."}, {status: 400});
  }
  return runWorker("web_predict.py", data);
}
