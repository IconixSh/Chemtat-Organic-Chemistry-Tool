export default function FullscreenButton({expanded=false,onClick}){
  const label=expanded?"Exit full screen":"Full screen";
  return <button className="viewerFullscreen" type="button" aria-label={label} title={label} onClick={onClick}>
    <svg viewBox="0 0 24 24" width="21" height="21" aria-hidden="true" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round" strokeLinejoin="round">
      <path d={expanded?"M3 9h6V3 M21 9h-6V3 M3 15h6v6 M21 15h-6v6":"M3 9V3h6 M15 3h6v6 M3 15v6h6 M15 21h6v-6"}/>
    </svg>
  </button>;
}
