import existing from "../route_rules.json";
import worksheet from "../named_reactions.json";

export default [...existing,...worksheet.filter(row=>row.smarts).map(row=>({id:row.ids[0],reagent:row.reagent,reagentFormula:row.reagentFormula}))];
