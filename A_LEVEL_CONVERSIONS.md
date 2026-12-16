# A-level conversion checks

The planner found 26 of 40 targets before these changes and 40 afterwards. Direct routes rose from 13 to 39. Steps count planner transformations, which can include several animated stages.

These examples sample the [AQA organic chemistry specification](https://www.aqa.org.uk/subjects/chemistry/a-level/chemistry-7405/specification/subject-content/organic-chemistry) and related extensions. They are not a complete syllabus. The test uses molecular structures, all reagents enabled and a four-step limit. Enter any second material shown after + as the coupling partner.

| Starting material and optional partner | Target | Previous steps | Current steps |
|---|---|---:|---:|
| Bromoethane | Ethylamine | 1 | 1 |
| 1-Chloropropane | Propan-1-amine | 3 | 1 |
| Ethanenitrile | Ethylamine | 1 | 1 |
| Propanenitrile | Propan-1-amine | 1 | 1 |
| Benzonitrile | Benzylamine | 1 | 1 |
| Ethanol | Chloroethane | Unsolved | 1 |
| Propan-2-ol | 2-Bromopropane | 2 | 1 |
| Ethanoic acid | Ethanoyl chloride | Unsolved | 1 |
| Propanoic acid | Propanoyl chloride | Unsolved | 1 |
| Ethanoyl chloride | Ethanoic acid | 2 | 1 |
| Ethanoyl chloride | Ethanamide | 3 | 1 |
| Ethanoyl chloride + ethanol | Ethyl ethanoate | 3 | 1 |
| Ethanoyl chloride + methylamine | N-Methylethanamide | Unsolved | 1 |
| Ethanoyl chloride + phenylamine | N-Phenylethanamide | Unsolved | 1 |
| Ethanoic anhydride | Ethanoic acid | Unsolved | 1 |
| Ethanoic anhydride + ethanol | Ethyl ethanoate | Unsolved | 1 |
| Ethanoic anhydride | Ethanamide | Unsolved | 1 |
| Ethanamide | Ethanoic acid | Unsolved | 1 |
| Ethanamide | Ethylamine | Unsolved | 1 |
| Ethanal | 2-Hydroxypropanenitrile | Unsolved | 1 |
| Propanone | 2-Hydroxy-2-methylpropanenitrile | Unsolved | 1 |
| Ethanol | Ethanoic acid | 2 | 2 |
| Ethanol | Ethene | 2 | 1 |
| Ethene | Ethanol | 3 | 1 |
| Ethene | Ethane-1,2-diol | 3 | 1 |
| Propene | Propane-1,2-diol | 1 | 1 |
| Cyclohexene | Cyclohexanol | 2 | 1 |
| Cyclohexene | Bromocyclohexane | Unsolved | 1 |
| Cyclohexene | 1,2-Dibromocyclohexane | Unsolved | 1 |
| Cyclohexanol | Cyclohexanone | 1 | 1 |
| Phenol | 2,4,6-Tribromophenol | 1 | 1 |
| Phenol | 4-Nitrophenol | 4 | 1 |
| Benzene | Chlorobenzene | 4 | 1 |
| Benzene | Ethylbenzene | 2 | 1 |
| Methylbenzene | Benzoic acid | 1 | 1 |
| Bromobenzene | Phenol | 1 | 1 |
| Nitrobenzene | Phenylamine | 1 | 1 |
| Ethanoic acid + ethanol | Ethyl ethanoate | 1 | 1 |
| Ethyl ethanoate | Ethanoic acid | 1 | 1 |
| Propanone | Propan-2-ol | 1 | 1 |

The checks compare the product graph with the requested structure. Unspecified stereochemistry, competing products, yields and experimental feasibility are outside this check. For example, the 4-nitrophenol route also allows formation of 2-nitrophenol. Some animations show net changes in bonding and omit intermediate species.

Run `python -m unittest test_alevel_conversions` in the project's RDKit environment to repeat the current checks.
