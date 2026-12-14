// Project bench landmarks onto an overlay so names stay upright as the camera orbits.
export function createBenchLabels(host, parts){
  const ns="http://www.w3.org/2000/svg";
  const overlay=document.createElementNS(ns,"svg");
  overlay.setAttribute("class","benchLabels");
  overlay.setAttribute("aria-hidden","true");
  host.appendChild(overlay);
  function element(tag,parent){
    const node=document.createElementNS(ns,tag);
    parent.appendChild(node);
    return node;
  }
  const leaders=element("g",overlay),names=element("g",overlay);
  const labels=parts.map(part=>{
    const line=element("line",leaders),dot=element("circle",leaders),name=element("text",names);
    dot.setAttribute("r","2.5");
    name.textContent=part.name;
    return {...part,line,dot,name,point:part.anchor.clone()};
  });
  function layoutRow(row,width,y,top){
    // Preserve projected left-to-right order, even when viewed from behind the bench.
    let right=width-8;
    for(let i=row.length-1;i>=0;i--){
      const item=row[i];
      item.left=Math.min(item.x-item.width/2,right-item.width);
      right=item.left-10;
    }
    let left=8;
    for(const item of row){
      item.left=Math.max(left,item.left);
      const x=item.left+item.width/2;
      left=item.left+item.width+10;
      item.name.setAttribute("x",x);
      item.name.setAttribute("y",y);
      item.line.setAttribute("x1",x);
      item.line.setAttribute("y1",y+(top?9:-9));
      item.line.setAttribute("x2",item.x);
      item.line.setAttribute("y2",item.y);
      item.dot.setAttribute("cx",item.x);
      item.dot.setAttribute("cy",item.y);
    }
  }
  function update(camera){
    const width=host.clientWidth,height=host.clientHeight;
    if(!width || !height || overlay.style.display==="none")return;
    camera.updateMatrixWorld();
    const visible=[];
    for(const item of labels){
      item.point.copy(item.anchor);
      item.object.localToWorld(item.point).project(camera);
      const {x,y,z}=item.point;
      const onScreen=Math.abs(x)<=1 && Math.abs(y)<=1 && Math.abs(z)<=1;
      for(const node of [item.line,item.dot,item.name])node.style.display=onScreen?"":"none";
      if(!onScreen)continue;
      item.x=(x+1)*width/2;
      item.y=(1-y)*height/2;
      item.width=item.name.getComputedTextLength();
      visible.push(item);
    }
    for(const top of [true,false]){
      const items=visible.filter(item=>item.top===top).sort((a,b)=>a.x-b.x);
      let row=[],used=0,y=top?20:height-52;
      for(const item of items){
        if(row.length && used+item.width>width-16){
          layoutRow(row,width,y,top);row=[];used=0;y+=top?20:-20;
        }
        row.push(item);used+=item.width+10;
      }
      layoutRow(row,width,y,top);
    }
  }
  return {update,show(value){overlay.style.display=value?"":"none";},dispose(){overlay.remove();}};
}
