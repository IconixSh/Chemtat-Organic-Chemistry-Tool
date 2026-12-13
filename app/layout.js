import "./style.css";

export const metadata = { title: "Chemtat · Organic chemistry", description: "Build molecules, compare isomers and explore organic reactions in 3D." };

export default function Layout({ children }) {
  return <html lang="en"><body>{children}</body></html>;
}
