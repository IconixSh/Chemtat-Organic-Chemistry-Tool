export const elementColors={
  H:"#cbd4de", C:"#405164", N:"#396bbf", O:"#cf4441", F:"#69a64c",
  P:"#c47b30", S:"#b39929", Cl:"#478d4b", Br:"#965035", I:"#815ca4",
  Mg:"#77a872", Na:"#8779bd", K:"#9469be", B:"#b98179", Si:"#8c8580",
  Fe:"#ae683f", Ni:"#538e78", Cu:"#ae6b43", Pd:"#83949d", Zn:"#7e8e9e"
};
export function elementColor(symbol){
  return elementColors[symbol.replace(/[+-]/g,"")]??"#78838c";
}
