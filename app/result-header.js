import {useEffect,useRef} from "react";

export default function ResultHeader({title,action,onEdit,children}){
  const heading=useRef(null);
  useEffect(()=>{
    const element=heading.current;
    if(!element.getClientRects().length)return;
    element.focus({preventScroll:true});
    if(element.getBoundingClientRect().top<0)element.scrollIntoView({block:"start"});
  },[]);
  return <div className="resultHeader">
    <h2 tabIndex={-1} ref={heading}>{title}</h2>
    {children}
    <button type="button" className="primary" onClick={onEdit}>{action}</button>
  </div>;
}
