"use client";

import React,{useEffect, useState} from "react";
import "./benzene-home.css";

export const workspaces = [
  {id:"isomerism", name:"Isomerism", hint:"Explore isomer types"},
  {id:"organic-synthesis", name:"Organic synthesis", hint:"Plan a reaction sequence"},
  {id:"molecule-builder", name:"Molecule builder", hint:"Build and inspect in 3D"},
  {id:"substitution-elimination", name:"Substitution / elimination", hint:"Compare reaction pathways"},
  {id:"structural-isomerism", name:"Structural isomerism", hint:"Connectivity · planned"},
  {id:"stereochemistry", name:"Stereochemistry", hint:"Shape and handedness"}
];

const desktop = {width:1120,height:424,cx:560,cy:211,r:104,lead:234,rows:[73,211,349]};
const mobile = {width:400,height:385,cx:200,cy:192,r:52,lead:73,rows:[66,192,318]};

function Ring({layout, phase, active, hover}){
  const {width,height,cx,cy,r,lead,rows}=layout;
  const compact=layout===mobile;
  const [angle,rotate]=useState([.54,-.13]);
  const drag=React.useRef(null);
  const size=compact?39:r*.9, key=compact?"small":"large";
  function project(x,y,z=0){
    const [pitch,yaw]=angle;
    const u=x*Math.cos(yaw)-y*Math.sin(yaw),v=x*Math.sin(yaw)+y*Math.cos(yaw);
    const depth=v*Math.sin(pitch)+z*Math.cos(pitch),scale=5/(5-depth);
    return {x:cx+size*u*scale,y:cy+size*(v*Math.cos(pitch)-z*Math.sin(pitch))*scale,z:depth,scale};
  }
  function vertex(i,radius){
    const a=(240+i*60)*Math.PI/180;
    return project(radius*Math.cos(a),radius*Math.sin(a));
  }
  const primitives=[];
  function stick(a,b,width,color,shine,id){
    const dx=b.x-a.x,dy=b.y-a.y,length=Math.hypot(dx,dy);
    primitives.push({z:(a.z+b.z)/2,node:<g key={id} transform={`translate(${a.x} ${a.y}) rotate(${Math.atan2(dy,dx)*180/Math.PI})`}>
      <rect width={length} height={width} y={-width/2} rx={width/2} fill={color}/>
      <rect width={length} height={width*.55} y={-width*.38} rx={width*.22} fill={shine}/></g>});
  }
  for(let i=0;i<6;i++){
    const c=vertex(i,1),h=vertex(i,1.77),next=vertex((i+1)%6,1);
    stick(c,next,size*.084,"#465e55","#b3c9b8","ring"+i);
    stick(c,h,size*.055,"#576e61","#cddac7","hydrogen"+i);
    if(i%2===phase)stick(vertex(i,.83),vertex((i+1)%6,.83),size*.045,"#859948","#e1f398","double"+i);
    for(const [atom,p,radius] of [["C",c,.165],["H",h,.103]]){
      primitives.push({z:p.z+.13,node:<g key={atom+i}>
        <circle cx={p.x} cy={p.y} r={radius*size*p.scale} fill={`url(#${key}${atom})`} stroke={active===i?"#e1f398":"#8da99b"} strokeWidth={active===i?1.8:.5}/>
        {!compact && <text x={p.x} y={p.y} dy=".36em" textAnchor="middle" fill={atom==="C"?"#fff":"#34483d"} fontSize={size*radius*.85}>{atom}</text>}</g>});
    }
  }
  return <svg className={compact?"ringDrawing phoneRing":"ringDrawing wideRing"}
    viewBox={`0 0 ${width} ${height}`} role="group" aria-label="3D benzene model. Drag or use the arrow keys to rotate." tabIndex={0}
    onKeyDown={e=>{if(e.key.startsWith("Arrow")){e.preventDefault();rotate(([p,q])=>[p+(e.key==="ArrowUp"?-.12:e.key==="ArrowDown"?.12:0),q+(e.key==="ArrowLeft"?-.12:e.key==="ArrowRight"?.12:0)]);}}}>
    <defs>{[["C","#dce8d9","#597369","#1b2927"],["H","#ffffff","#d4dfce","#728e80"]].map(([symbol,light,mid,dark])=>
      <radialGradient id={key+symbol} key={symbol} cx=".29" cy=".24" r=".79"><stop stopColor={light}/><stop offset=".48" stopColor={mid}/><stop offset="1" stopColor={dark}/></radialGradient>)}</defs>
    {workspaces.map(({id},i)=>{
      const h=vertex(i,1.77),dir=[0,4,5].includes(i)?-1:1;
      const ey=rows[[0,0,1,2,2,1][i]],ex=cx+dir*lead;
      const d=`M ${h.x} ${h.y} L ${ex-dir*(compact?6:35)} ${ey} L ${ex} ${ey}`;
      return <a className={active===i?"ringEdge selected":"ringEdge"} key={id} href={"#"+id} tabIndex={-1} onPointerEnter={()=>hover(i)} onPointerLeave={()=>hover(null)}>
        <path className="leaderBond" d={d}/><path className="spokeHit" d={d}/></a>;
    })}
    <g pointerEvents="none">{primitives.sort((a,b)=>a.z-b.z).map(p=>p.node)}</g>
    <ellipse cx={cx} cy={cy} rx={size*1.62} ry={size*1.75} fill="transparent" style={{cursor:"grab",touchAction:"none"}}
      onPointerDown={e=>{drag.current=[e.clientX,e.clientY,...angle];e.currentTarget.setPointerCapture(e.pointerId)}}
      onPointerMove={e=>{if(drag.current){const [x,y,p,q]=drag.current;rotate([p+(e.clientY-y)/90,q+(e.clientX-x)/90]);}}}
      onLostPointerCapture={()=>{drag.current=null;}}/>
    {workspaces.map(({id,name},i)=>{const c=vertex(i,1);return <a key={id} href={"#"+id} aria-label={name} tabIndex={-1}
      onPointerEnter={()=>hover(i)} onPointerLeave={()=>hover(null)}><circle cx={c.x} cy={c.y} r={size*.17*c.scale} fill="transparent"/></a>;})}
  </svg>;
}

export default function BenzeneHome(){
  const [pointed,hover]=useState(null),[focused,focus]=useState(null);
  const [phase,shift]=useState(0),[running,play]=useState(false);
  const active=pointed??focused;
  useEffect(()=>{
    const media=window.matchMedia("(prefers-reduced-motion: reduce)");
    const sync=()=>play(!media.matches);
    sync();media.addEventListener("change",sync);
    return ()=>media.removeEventListener("change",sync);
  },[]);
  useEffect(()=>{
    if(!running || active!==null)return;
    const timer=setInterval(()=>shift(p=>1-p),1900);
    return ()=>clearInterval(timer);
  },[running,active]);
  return <main className="chemHome">
    <header className="indexMast"><strong>Reaction Pathway Predictor</strong><span>Workspace index</span></header>
    <div className="indexTitle"><h1>Organic chemistry</h1><p>Choose a bond to open a workspace.</p></div>
    <nav className="benzenePlate" aria-label="Chemistry workspaces">
      {[desktop,mobile].map(layout=><Ring key={layout.width} layout={layout} phase={active===null?phase:active%2} active={active} hover={hover}/>)}
      {workspaces.map(({id,name,hint},i)=><a className={"indexDestination place"+i} key={id} href={"#"+id}
        data-active={active===i} onPointerEnter={()=>hover(i)} onPointerLeave={()=>hover(null)}
        onFocus={()=>focus(i)} onBlur={()=>focus(null)}>
        <span>{id==="stereochemistry"?<>Stereo<wbr/>chemistry</>:name}</span><small>{hint}</small>
      </a>)}
    </nav>
    <div className="resonanceKey"><div><h2>Benzene resonance</h2>
      <p>Drag the model to rotate it. The two drawings represent six delocalized π electrons shared around the ring.</p></div>
      <button type="button" onClick={()=>play(!running)}><span aria-hidden="true">{running?"Ⅱ":"▷"}</span> {running?"Pause":"Play"} resonance</button>
    </div>
  </main>;
}
