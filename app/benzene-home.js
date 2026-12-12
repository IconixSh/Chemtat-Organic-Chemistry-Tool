"use client";

import {useEffect, useState} from "react";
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
  const vertices=workspaces.map((_,i)=>{
    const a=(240+i*60)*Math.PI/180;
    return [cx+r*Math.cos(a),cy+r*Math.sin(a)];
  });
  const inner=([x,y])=>[cx+.82*(x-cx), cy+.82*(y-cy)];
  return <svg className={layout===mobile?"ringDrawing phoneRing":"ringDrawing wideRing"}
    viewBox={`0 0 ${width} ${height}`} aria-hidden="true">
    {workspaces.map(({id},i)=>{
      const [x,y]=vertices[i], [nextX,nextY]=vertices[(i+1)%6];
      const [u,v]=inner(vertices[i]), [U,V]=inner(vertices[(i+1)%6]);
      const dir=x<cx?-1:1, ey=rows[[0,0,1,2,2,1][i]], ex=cx+dir*lead;
      const bend=layout===mobile ? x+dir*12 : x+dir*30;
      const spoke=`M ${x} ${y} L ${bend} ${ey} L ${ex} ${ey}`;
      return <g key={id} className={active===i?"ringEdge selected":"ringEdge"}>
        <line className="outerBond" x1={x} y1={y} x2={nextX} y2={nextY}/>
        <line className="innerBond" data-visible={i%2===phase} x1={u} y1={v} x2={U} y2={V}/>
        <a href={"#"+id} tabIndex={-1} onPointerEnter={()=>hover(i)} onPointerLeave={()=>hover(null)}>
          <path className="leaderBond" d={spoke}/><path className="spokeHit" d={spoke}/>
          <circle cx={x} cy={y} r={layout===mobile?8:12} className="carbonGround"/>
          <text className="carbonLetter" x={x} y={y} dy=".34em">C</text>
        </a>
      </g>;
    })}
    <text className="ringFormula" x={cx} y={cy} dy=".33em">C₆H₆</text>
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
      <p>The two drawings represent six delocalized π electrons shared around the ring.</p></div>
      <button type="button" onClick={()=>play(!running)}><span aria-hidden="true">{running?"Ⅱ":"▷"}</span> {running?"Pause":"Play"} resonance</button>
    </div>
  </main>;
}
