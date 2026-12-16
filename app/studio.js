import {createContext,useEffect,useRef,useState} from "react";

export const PanMode=createContext(false);

const icons={
  pan:"M12 2v20M2 12h20M8 6l4-4 4 4M8 18l4 4 4-4M6 8l-4 4 4 4M18 8l4 4-4 4",
  book:"M12 6Q7 3 2 5v14q5-2 10 1 5-3 10-1V5q-5-2-10 1v14M5 9h4m6 0h4M5 13h4",
  hydrogen:"M6 4v16M18 4v16M6 12h12",
  isomers:"M12 2v3m0 4v6m0 4v3M2 17l6-12v12zM22 17 16 5v12z",
  synthesis:"M3 7h16l-4-4m6 14H5l4 4",
  reaction:"M3 12h7l7-7m-5 0h5v5m-7 2 7 7m-5 0h5v-5",
  search:"M16 16l5 5M18 10a8 8 0 1 1-16 0 8 8 0 1 1 16 0",
  open:"M5 19 19 5M6 5h13v13",
  contacts:"M9 12a4 4 0 1 1-8 0 4 4 0 1 1 8 0M23 12a4 4 0 1 1-8 0 4 4 0 1 1 8 0M12 5v2m0 4v2m0 4v2",
  help:"M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0M9 9a3 3 0 1 1 4 3c-1 .5-1 1-1 2m0 3v.1",
  orbit:"M2 12a10 5 0 1 0 20 0 10 5 0 1 0-20 0M12 2a5 10 0 1 0 0 20 5 10 0 1 0 0-20",
  reset:"M3 4v6h6M3 10a9 9 0 1 1 2 8",
  plus:"M10 5v10M5 10h10M17 17l5 5M18 10a8 8 0 1 1-16 0 8 8 0 1 1 16 0",
  minus:"M5 10h10M17 17l5 5M18 10a8 8 0 1 1-16 0 8 8 0 1 1 16 0",
  fit:"M3 9V3h6M15 3h6v6M3 15v6h6M15 21h6v-6M9 12h6M12 9v6",
  grid:"M3 3h18v18H3zM9 3v18M15 3v18M3 9h18M3 15h18",
  labels:"M3 7V4h18v3M12 4v16M8 20h8",
  layers:"M2 7l10-5 10 5-10 5zM2 12l10 5 10-5M2 17l10 5 10-5",
  panel:"M2 4h20v16H2zM14 4v16",
  cube:"M3 7l9-5 9 5v10l-9 5-9-5zM3 7l9 5 9-5M12 12v10",
  ring:"M3 7l9-5 9 5v10l-9 5-9-5zM7 9l5-3M17 9v6M7 15l5 3",
  prev:"M18 5 8 12l10 7zM5 5v14",
  next:"M6 5l10 7-10 7zM19 5v14",
  play:"M6 4l13 8-13 8z",
  pause:"M7 4v16M17 4v16"
};

export function Glyph({name}){
  return <svg aria-hidden="true" width="19" height="19" viewBox="0 0 24 24" fill={name==="play"?"currentColor":"none"}
    stroke="currentColor" strokeLinecap="round" strokeLinejoin="round" strokeWidth="1.7"><path d={icons[name]}/></svg>;
}

export function Tool({name,label,active,onClick,disabled}){
  return <button type="button" className="studioTool" title={label} aria-label={label} aria-pressed={active} onClick={onClick} disabled={disabled}><Glyph name={name}/></button>;
}

export function ViewerTools({children,className="studioRail",horizontal=false}){
  const [expanded,setExpanded]=useState(true);
  const label=expanded?"Collapse viewer controls":"Expand viewer controls";
  return <div className={className} role="group" aria-label="Canvas tools">
    <button type="button" className="studioTool railToggle" title={label} aria-label={label}
      aria-expanded={expanded} onClick={()=>setExpanded(open=>!open)}>
      <svg width="16" height="16" viewBox="0 0 16 16" fill="none" aria-hidden="true">
        <path d="M3 6l5 5 5-5" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round"/>
      </svg>
    </button>
    {horizontal?<div className="railItems" inert={!expanded}>{children}</div>:expanded && children}
  </div>;
}

// Keep the toolbar outside the SVG so picking and dragging still use the
// model's own coordinate system, including when the view is magnified.
export function ModelBoard({children,onReset,zoom,setZoom,extraTools,viewerTools,allowPan=true,horizontalTools=false}){
  const [pan,setPan]=useState(false);
  const [grid,showGrid]=useState(true);
  const [labels,showLabels]=useState(true);
  const [localZoom,magnify]=useState(1);
  const value=zoom??localZoom;
  const change=setZoom??magnify;
  const paper=useRef(null);
  useEffect(()=>{
    const node=paper.current;
    function wheel(event){
      // Orbital canvases have their own camera controls.
      if(event.target.closest(".orbitalCanvas") || !event.deltaY)return;
      event.preventDefault();
      const unit=event.deltaMode===1?16:event.deltaMode===2?node.clientHeight:1;
      const factor=Math.exp(-event.deltaY*unit*(event.ctrlKey?.012:.0025));
      change(previous=>Math.max(.5,Math.min(3,previous*factor)));
    }
    node.addEventListener("wheel",wheel,{passive:false});
    return ()=>node.removeEventListener("wheel",wheel);
  },[change]);
  return <div className="modelBoard" data-grid={grid} data-labels={labels}>
    <ViewerTools horizontal={horizontalTools}>
      <Tool name="plus" label="Zoom in" disabled={value>=3} onClick={()=>change(Math.min(3,value+.25))}/>
      {extraTools && <input className="railZoom" aria-label="Zoom" type="range" min=".5" max="3" step=".05" value={value} onChange={e=>change(+e.target.value)}/>}
      <Tool name="minus" label="Zoom out" disabled={value<=.5} onClick={()=>change(Math.max(.5,value-.25))}/>
      <Tool name="fit" label="Reset 3D view" onClick={()=>{change(1);setPan(false);onReset();}}/>
      <span/>
      {allowPan && <Tool name="pan" label="Pan view" active={pan} onClick={()=>setPan(v=>!v)}/>}
      <Tool name="grid" label="Graph paper" active={grid} onClick={()=>showGrid(!grid)}/>
      <Tool name="labels" label="Atom symbols" active={labels} onClick={()=>showLabels(!labels)}/>
      {extraTools}{viewerTools}
    </ViewerTools>
    <div ref={paper} className="modelPaper" data-pan={allowPan && pan} style={{"--magnification":zoom==null?value:1}}><PanMode.Provider value={allowPan && pan}>{children}</PanMode.Provider></div>
  </div>;
}

export function StudioRail({command,projection,layers,toggle}){
  return <ViewerTools>
    <Tool name="plus" label="Zoom in" disabled={projection} onClick={()=>command.current?.(.8)}/>
    <Tool name="minus" label="Zoom out" disabled={projection} onClick={()=>command.current?.(1.25)}/>
    <Tool name="fit" label="Reset 3D view" disabled={projection} onClick={()=>{if(layers.pan)toggle("pan");command.current?.(0);}}/>
    <Tool name="pan" label="Pan view" active={!!layers.pan} disabled={projection} onClick={()=>toggle("pan")}/>
    <span/>
    {[["grid","Graph paper"],["labels","Atom symbols"],["layers","Reaction halos"],["panel","Step inspector"]].map(([name,label])=>
      <Tool key={name} name={name} label={label} active={layers[name]} disabled={projection && name==="layers"} onClick={()=>toggle(name)}/>)}
  </ViewerTools>;
}
