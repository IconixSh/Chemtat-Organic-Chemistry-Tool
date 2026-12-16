export function pairKey(a,b){
  return a<b ? a+"-"+b : b+"-"+a;
}

function weights(edges,weight){
  return new Map(edges.map(([a,b,value])=>[pairKey(a,b),weight??value]));
}

// Keep identities across the whole trajectory, including frames where an
// interaction is absent. Steric contacts (frame[4]) are never bonds.
export function reactionBonds(row){
  if(!row?.frames.length)return null;
  const first=row.frames[0],last=row.frames.at(-1);
  const start=weights(first[2],1),end=weights(last[2],1);
  const multiple=weights(row.multipleBonds??[]);
  const changingPi=new Set();
  const pairs=new Map();
  for(const frame of row.frames){
    for(const [a,b] of frame[6]??[])changingPi.add(pairKey(a,b));
    for(const edges of [frame[2],frame[3]]){
      for(const [a,b] of edges)pairs.set(pairKey(a,b),[Math.min(a,b),Math.max(a,b)]);
    }
  }
  const entries=Array.from(pairs,([key,[a,b]])=>{
    const pi=changingPi.has(key);
    const order=pi?2:multiple.get(key)??1;
    const sigmaChange=(end.get(key)??0)-(start.get(key)??0);
    const ref=sigmaChange>0 || pi ? last : first;
    const length=Math.hypot(...ref[1][a].map((v,k)=>v-ref[1][b][k]));
    return {key,bond:[a,b,order],sigmaChange,pi,length};
  });
  entries.sort((a,b)=>Number(!!(b.pi||b.sigmaChange))-Number(!!(a.pi||a.sigmaChange)));
  const changing=entries.flatMap((entry,i)=>entry.pi||entry.sigmaChange?[i]:[]);
  return {entries,changing,roles:row.cameraAtoms??{},bonds:entries.map(e=>e.bond),indices:new Map(entries.map((e,i)=>[e.key,i])),
    symbols:first[0].map(s=>s.replace(/[+-]/g,""))};
}

// Show formal charges between steps. During bond transfer, δ marks a
// developing or disappearing charge, not a calculated charge magnitude.
export function chargeSigns(frame,sites,initial){
  const signs=frame[0].map(label=>label.replace(/[A-Za-z]/g,"").replaceAll("-","−"));
  const leaving=sites?.["leaving group"], donor=sites?.base??sites?.nucleophile;
  const changing=i=>frame[3].some(([a,b])=>a===i||b===i);
  if(changing(leaving))signs[leaving]=initial[leaving].endsWith("+")?"δ+":"δ−";
  if(changing(donor))signs[donor]=initial[donor].endsWith("-")?"δ−":"δ+";
  return signs;
}

export function bondFrame(catalog,frame){
  const partial=weights(frame[3]),solid=weights(frame[2],1),pi=weights(frame[6]??[]);
  return {...catalog,positions:frame[1],strengths:catalog.entries.map(({key,bond,pi:changingPi})=>({
    sigma:solid.get(key)??partial.get(key)??0,
    pi:changingPi?(pi.get(key)??0):Number(bond[2]>1)
  }))};
}
