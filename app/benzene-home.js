"use client";

import React,{useEffect, useState} from "react";
import "./benzene-home.css";

export const workspaces = [
  {id:"isomerism", name:"Isomerism", hint:"Compare connectivity and stereochemistry"},
  {id:"organic-synthesis", name:"Organic synthesis", hint:"Plan a reaction sequence"},
  {id:"molecule-builder", name:"Molecule builder", hint:"Build and inspect in 3D"},
  {id:"substitution-elimination", name:"Substitution / elimination", hint:"Compare reaction pathways"},
  {id:"molecule-search", name:"Molecule search", hint:"Find compounds and explore their structures"}
];

function Ring({width,height,phase,active,hover,focus}){
  const compact=width<=650,cx=width/2,cy=height/2;
  const lead=width*(compact?.1825:.209),rows=[height*.18,cy,height*.82];
  const [angle,rotate]=useState([.54,-.13]);
  const drag=React.useRef(null);
  const size=Math.min(width*(compact?.133:.148),height*.225), key="benzene";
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
  const [pitch,yaw]=angle;
  const matrix=[Math.cos(yaw),Math.sin(yaw)*Math.cos(pitch),-Math.sin(yaw),Math.cos(yaw)*Math.cos(pitch),cx,cy];
  primitives.push({z:0,node:<text key="title" className="ochemTitle" transform={`matrix(${matrix.join(" ")})`}
    dy=".32em" textAnchor="middle" fontSize={size*.63} textLength={size*1.47}
    lengthAdjust="spacingAndGlyphs" fill="url(#ochemMint)">Ochem</text>});
  function labelOffset(i){
    const h=vertex(i,1.77),a=(240+i*60)*Math.PI/180-.13;
    const v=1.77*Math.sin(a),scale=5/(5-v*Math.sin(.54));
    return {x:(h.x-cx-size*1.77*Math.cos(a)*scale)*.06,
            y:(h.y-cy-size*v*Math.cos(.54)*scale)*.18};
  }
  for(let i=0;i<6;i++){
    const c=vertex(i,1),h=vertex(i,1.77),next=vertex((i+1)%6,1);
    stick(c,next,size*.084,"hsl(164 16% 32%)","hsl(164 17% 75%)","ring"+i);
    stick(c,h,size*.055,"hsl(164 16% 39%)","hsl(164 20% 82%)","hydrogen"+i);
    if(i%2===phase)stick(vertex(i,.83),vertex((i+1)%6,.83),size*.045,"hsl(164 36% 44%)","hsl(164 48% 77%)","double"+i);
    for(const [atom,p,radius] of [["C",c,.165],["H",h,.103]]){
      primitives.push({z:p.z+.13,node:<g key={atom+i}>
        <circle cx={p.x} cy={p.y} r={radius*size*p.scale} fill={`url(#${key}${atom})`} stroke={active===i?"hsl(164 48% 77%)":"hsl(164 16% 61%)"} strokeWidth={active===i?1.8:.5}/>
        {!compact && <text x={p.x} y={p.y} dy=".36em" textAnchor="middle" fill={atom==="C"?"hsl(164 16% 98%)":"hsl(164 16% 24%)"} fontSize={size*radius*.85}>{atom}</text>}</g>});
    }
  }
  return <><svg className="ringDrawing"
    viewBox={`0 0 ${width} ${height}`} role="group" aria-label="Ochem. 3D benzene model. Drag or use the arrow keys to rotate." tabIndex={0}
    onKeyDown={e=>{if(e.key.startsWith("Arrow")){e.preventDefault();rotate(([p,q])=>[p+(e.key==="ArrowUp"?-.12:e.key==="ArrowDown"?.12:0),q+(e.key==="ArrowLeft"?-.12:e.key==="ArrowRight"?.12:0)]);}}}>
    <defs><linearGradient id="ochemMint" x2="0" y2="1"><stop stopColor="hsl(164 48% 83%)"/><stop offset=".65" stopColor="hsl(164 48% 66%)"/><stop offset="1" stopColor="hsl(164 24% 52%)"/></linearGradient>{[["C","hsl(164 25% 88%)","hsl(164 16% 40%)","hsl(164 21% 13%)"],["H","hsl(164 16% 98%)","hsl(164 21% 84%)","hsl(164 16% 50%)"]].map(([symbol,light,mid,dark])=>
      <radialGradient id={key+symbol} key={symbol} cx=".29" cy=".24" r=".79"><stop stopColor={light}/><stop offset=".48" stopColor={mid}/><stop offset="1" stopColor={dark}/></radialGradient>)}</defs>
    {workspaces.map(({id},i)=>{
      const h=vertex(i,1.77),dir=[0,4,5].includes(i)?-1:1;
      const offset=labelOffset(i);
      const ey=rows[[0,0,1,2,2,1][i]]+offset.y,ex=cx+dir*lead+offset.x;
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
  </svg>
      {workspaces.map(({id,name,hint},i)=><a className={"indexDestination place"+i} key={id} href={"#"+id}
        style={{translate:`${labelOffset(i).x}px ${labelOffset(i).y}px`}} data-active={active===i} onPointerEnter={()=>hover(i)} onPointerLeave={()=>hover(null)}
        onFocus={()=>focus(i)} onBlur={()=>focus(null)}>
        <span>{name}</span><small>{hint}</small>
      </a>)}
  </>;
}

export default function BenzeneHome(){
  const [pointed,hover]=useState(null),[focused,focus]=useState(null);
  const [phase,shift]=useState(0),[running,play]=useState(false);
  const active=pointed??focused;
  const plate=React.useRef(null);
  const [viewport,resize]=useState({width:1120,height:700});
  useEffect(()=>{
    const observer=new ResizeObserver(([entry])=>{
      const {width,height}=entry.contentRect;
      if(width && height)resize({width,height});
    });
    observer.observe(plate.current);
    return ()=>observer.disconnect();
  },[]);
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
    <nav className="benzenePlate" ref={plate} aria-label="Chemistry workspaces">
      <Ring {...viewport} phase={active===null?phase:active%2} active={active} hover={hover} focus={focus}/>
    </nav>
  </main>;
}
