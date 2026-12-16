"use client";
import {useLayoutEffect,useRef} from "react";

// Anchor coordinates are local to the viewport, including its current zoom.
// Three.js renderers can request a new placement after moving the camera.
export function CanvasNote({anchor,refresh,children,tone}){
  const ref=useRef(null);
  useLayoutEffect(()=>{
    const note=ref.current,host=note.parentElement;
    function place(){
      const p=anchor(host);
      const w=host.clientWidth,h=host.clientHeight;
      if(!p || p.x<0 || p.y<0 || p.x>w || p.y>h){note.style.visibility="hidden";return;}
      const gap=(p.r??0)+18, width=note.offsetWidth,height=note.offsetHeight;
      const clamp=(v,max)=>Math.max(5,Math.min(v,max-5));
      let x=p.x-width/2,y=p.y-height/2;
      // Prefer the outside of the molecule. On narrow screens use the space
      // above or below the arrow instead of covering the selected bond.
      const room=width+gap+5;
      if(p.x>=room && (p.x<w/2 || w-p.x<room)){
        x=p.x-gap-width;
      }else if(w-p.x>=room){
        x=p.x+gap;
      }else{
        const above=p.y>=height+gap+5;
        const below=h-p.y>=height+gap+5;
        const useTop=above && (p.y<h/2 || !below);
        y=useTop?p.y-gap-height:p.y+gap;
        x=useTop || p.x>=w/2?w-width-5:5;
      }
      note.style.left=clamp(x,w-width)+"px";
      note.style.top=clamp(y,h-height)+"px";
      note.style.visibility="visible";
    }
    if(refresh)refresh.current=place;
    const observer=new ResizeObserver(place);
    observer.observe(host);observer.observe(note);place();
    return ()=>{observer.disconnect();if(refresh)refresh.current=null;};
  },[anchor,refresh]);
  return <div ref={ref} role="tooltip" className="canvasNote" data-tone={tone}>{children}</div>;
}

export function AttackNote({point,index,anchor,refresh}){
  if(!point || index==null)return null;
  const path=point.approaches?.[index];
  const backside=point.arrows?.length===1;
  return <CanvasNote anchor={anchor} refresh={refresh} tone={path?"blocked":"open"}>
    <strong>{path?.label??(backside?"Backside attack":"Attack on the carbocation")}</strong>
    {path?.reason??(backside?
      "The donor overlaps with the C–leaving group σ* orbital from behind, inverting the carbon.":
      "The nucleophile can overlap with the empty p orbital from either face of the planar carbon.")}
  </CanvasNote>;
}
