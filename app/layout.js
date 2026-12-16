import "@fontsource-variable/instrument-sans";
import "@fontsource/dm-mono/latin-400.css";
import "./style.css";

const title="Chemtat · Organic chemistry",description="Build molecules, compare isomers and explore organic reactions in 3D.";
export const metadata = {title,description,openGraph:{title,description,type:"website"},other:{"page-type":"software","site-kind":"software"}};
export const viewport={themeColor:"#eef0f3"};

export default function Layout({ children }) {
  return <html lang="en" data-type="software" data-radius="soft" data-buttons="pill" data-ground="sky"><body>{children}</body></html>;
}
