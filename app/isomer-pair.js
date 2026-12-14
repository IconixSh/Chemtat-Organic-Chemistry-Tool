"use client";
import {elementColor} from "./element-colors";
import {useRef,useState} from "react";

import {ModelBoard} from "./studio";

export default function PairView({models}){
  const [overlap,setOverlap]=useState(0),[angle,turn]=useState([0,.16]),[frame,twist]=useState(24);
  const [aligned,align]=useState(false);
  const drag=useRef(null);
  const {left,right,torsion,initial}=models;
  const radius=Math.max(1,...[...left.positions,...right.positions].map(p=>Math.hypot(...p)));
  const scale=69/radius;
  const parts=[];
  [left,right].forEach((model,side)=>{
    const positions=side?(torsion?torsion[frame]:aligned?right.positions:initial):left.positions;
    const color=side?"#b24c28":"#226e77";
    const points=positions.map(([x,y,z])=>{
      const [yaw,pitch]=angle, depth=z*Math.cos(yaw)-x*Math.sin(yaw);
      return [210+(side?1:-1)*98*(1-overlap/100)+scale*(x*Math.cos(yaw)+z*Math.sin(yaw)),
        95-scale*(y*Math.cos(pitch)-depth*Math.sin(pitch)),depth*Math.cos(pitch)+y*Math.sin(pitch)];
    });
    model.bonds.forEach(([a,b,order],i)=>{
      const [x,y,z]=points[a],[u,v,w]=points[b],len=Math.hypot(u-x,v-y)||1;
      for(const off of order===2?[-2,2]:order===3?[-3,0,3]:[0]){
        const dx=off*(y-v)/len,dy=off*(u-x)/len;
        parts.push([Math.min(z,w),<line key={side+"b"+i+"-"+off} x1={x+dx} y1={y+dy} x2={u+dx} y2={v+dy} stroke={color} strokeWidth="2.4"/>]);
      }
    });
    points.forEach(([x,y,z],i)=>{
      const symbol=model.symbols[i],r=symbol==="H"?4:9;
      parts.push([z,<g key={side+"a"+i}><title>{(side?"B":"A")+" · "+symbol}</title><circle cx={x} cy={y} r={r} fill={elementColor(symbol)} stroke={color} strokeWidth="1.6"/>
        {r>4&&<text x={x} y={y+3} textAnchor="middle" fontSize="9" fill="white">{symbol}</text>}</g>]);
    });
  });
  return <figure><figcaption>3D comparison · A in teal, B in rust. Drag to rotate both models.</figcaption>
    <ModelBoard onReset={()=>turn([0,.16])}>
    <svg viewBox="0 0 420 190" style={{width:"100%",touchAction:"none",cursor:"grab"}} aria-label="Paired ball-and-stick molecular models"
      onPointerDown={e=>{drag.current=[e.clientX,e.clientY,...angle];e.currentTarget.setPointerCapture(e.pointerId)}}
      onPointerMove={e=>{if(drag.current){const [x,y,a,b]=drag.current;turn([a+(e.clientX-x)/80,b+(e.clientY-y)/80]);}}}
      onLostPointerCapture={()=>{drag.current=null}}>
      {parts.sort((a,b)=>a[0]-b[0]).map(p=>p[1])}</svg></ModelBoard>
    <label>Overlay models <input type="range" min="0" max="100" value={overlap} onChange={e=>{setOverlap(+e.target.value);align(true);}}/></label>
    <button onClick={()=>{align(!overlap);setOverlap(overlap?0:100);}}>{overlap?"Separate models":"Align and overlay"}</button>
    {torsion&&<label>Butane dihedral angle · {180-frame*5}° <input type="range" min="0" max="24" value={frame} onChange={e=>twist(+e.target.value)}/></label>}
    <p>{torsion?"Overlay the models and rotate B to 180° to match A.":"Overlay uses rotation and translation. Rotate the view to inspect atoms that still point in different directions."}</p></figure>;
}
