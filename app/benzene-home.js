"use client";

import {useEffect,useRef,useState} from "react";
import {Glyph} from "./studio";
import "./benzene-home.css";

export const workspaces = [
  {id:"isomerism", name:"Isomerism", short:"Isomerism", icon:"isomers", hint:"Compare structures and mirror images"},
  {id:"organic-synthesis", name:"Organic synthesis", short:"Synthesis", icon:"synthesis", hint:"Plan a conversion or test a reaction"},
  {id:"named-reactions", name:"Named reactions", short:"Named reactions", icon:"book", hint:"Explore reactions and mechanisms"},
  {id:"molecule-builder", name:"Molecule builder", short:"Builder", icon:"cube", hint:"Build and inspect in 3D"},
  {id:"substitution-elimination", name:"Substitution / elimination", short:"Sub / Elim", icon:"reaction", hint:"Compare reaction pathways"},
  {id:"molecule-search", name:"Molecule search", short:"Search", icon:"search", hint:"Look up a name or structure"}
];

// Precomputed RDKit conformers in angstroms. Each pair of lists holds atoms and bonds.
import models from "./home-molecules.json";

const layouts=[[49,-.58],[33,.55],[54,.45],[47,.5],[34,-.6],[53,-.76]];
function draw(g,i,t){
 const [s,r]=layouts[i];
 const {width,height}=g.canvas;
 g.clearRect(0,0,width,height);
 const colors={C:['#899fcd','#354d80','#192b58'],O:['#feb4bd','#d45b71','#963354'],H:['#ffffff','#eff5ff','#9aaed4'],N:['#a5d6ff','#4978df','#1e4099']};

  const q=t+i*2.3,a=.48*Math.sin(q)+i*.07,b=.3*Math.cos(q)+.22,h=r+.16*Math.cos(q);
  g.save();
  g.translate(width/2,height/2);
  const [atoms,bonds]=models[i];
  const pts=atoms.map(([el,X,Y,Z])=>{
    const v=Y*Math.cos(a)-Z*Math.sin(a),z=Z*Math.cos(a)+Y*Math.sin(a),u=X*Math.cos(b)-z*Math.sin(b);
    return [s*(u*Math.cos(h)-v*Math.sin(h)),s*(u*Math.sin(h)+v*Math.cos(h)),X*Math.sin(b)+z*Math.cos(b),el];
  });
  // A bond midpoint changes depth order with its endpoints as the model turns.
  // Paint sticks first so they never jump across the face of a bonded atom.
  for(const [j,k,n] of bonds){
    const [x,y]=pts[j],[X,Y]=pts[k];
    g.save();
    g.translate(x,y);
    g.rotate(Math.atan2(Y-y,X-x));
    for(let m=0;m<n;m++){
      const offset=(m-(n-1)/2)*s*.205,w=s*(n>1?.13:.19);
      const l=g.createLinearGradient(0,offset-w/2,0,offset+w/2);
      l.addColorStop(0,'#607aaf');
      l.addColorStop(.35,'#cad9f2');
      l.addColorStop(1,'#455e94');
      g.fillStyle=l;
      g.fillRect(0,offset-w/2,Math.hypot(Y-y,X-x),w)
    }
    g.restore();
  }
  for(const [x,y,,el] of pts.sort((a,b)=>a[2]-b[2])){
    const R=s*(el==='H'?.275:.47),l=g.createRadialGradient(x-R*.36,y-R*.45,0,x,y,R);
    l.addColorStop(0,'white');colors[el].forEach((color,k)=>l.addColorStop([.27,.72,1][k],color));
    g.fillStyle=l;
    g.beginPath();
    g.arc(x,y,R,0,Math.PI*2);
    g.fill();
  }
  g.restore();
}

export function FloatingMolecules({search=false}){
  const layer=useRef(null),elapsed=useRef(0);
  const [running,setRunning]=useState(true);
  useEffect(()=>{
    const canvases=Array.from(layer.current.children);
    const contexts=canvases.map(canvas=>canvas.getContext("2d"));
    const narrow=window.matchMedia("(max-width: 800px)");
    let frame,last;
    function paint(time){
      if(last===undefined || time-last>=15){
        if(last!==undefined)elapsed.current+=Math.min(time-last,100);
        last=time;
        const seconds=elapsed.current/1000;
        contexts.forEach((ctx,i)=>{
          if(!ctx || (!search && narrow.matches && i!==1 && i!==4))return;
          // Stagger the paths while keeping the central navigation clear.
          const phase=seconds*(.64+i*.042)+i*2.1;
          const small=i===1 || i===4;
          const x=Math.sin(phase)*(!search && narrow.matches?25:small?23:13);
          const y=Math.cos(phase*.84+i)*(narrow.matches?6:small?22:10);
          canvases[i].style.transform="translate("+x+"%,"+y+"%)";
          draw(ctx,i,seconds*.72);
        });
      }
      if(running)frame=requestAnimationFrame(paint);
    }
    function refresh(){
      cancelAnimationFrame(frame);
      last=undefined;
      canvases.forEach(canvas=>{canvas.width=canvas.height=!search && narrow.matches?112:320;});
      paint(performance.now());
    }
    refresh();
    narrow.addEventListener("change",refresh);
    return ()=>{
      cancelAnimationFrame(frame);
      narrow.removeEventListener("change",refresh);
    };
  },[running,search]);
  const label=running?"Pause floating molecules":"Play floating molecules";
  return <>
    <div ref={layer} className="homeMolecules" data-visual="" aria-hidden="true">
      {models.map((_,i)=><canvas width="320" height="320" key={i}/>)}
    </div>
    <button className="motionToggle" type="button" title={label} aria-label={label}
      onClick={()=>setRunning(value=>!value)}><Glyph name={running?"pause":"play"}/></button>
  </>;
}

export default function BenzeneHome(){
  return <>
    <a className="skipChem" href="#tools" onClick={e=>{e.preventDefault();document.getElementById("tools").focus();}}>Skip to workspaces</a>
    <main className="chemHome">
      <section className="hero" data-enter="">
      <FloatingMolecules/>
      <div className="wrap">
        <h1 className="homeIdentity">
          <span className="homeWord">Chemtat</span>{" "}
          <span className="chemSubject">A Habitat for Organic chemistry</span>
        </h1>
        <nav id="tools" tabIndex={-1} aria-label="Chemistry workspaces">
          {workspaces.map(({id,name,hint,icon})=><a key={id} href={"#"+id}>
            <Glyph name={icon}/>
            <span>{name}<small>{hint}</small></span><Glyph name="open"/>
          </a>)}
        </nav>
      </div></section>
    </main>
  </>;
}
