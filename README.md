# SN1/SN2 Predictor Engine

This branch runs the predictor in a Next.js web interface backed by Python and RDKit. The original Tkinter notebook is also included.

## Run the web app

Install Node.js 22.16 or later and activate a Python environment with RDKit and NumPy. For a new Conda environment, run:

```sh
conda create -n pathway-web -c conda-forge python=3.13 rdkit numpy
conda activate pathway-web
python -m pip install -r requirements-naming.txt
```

From the repository root on this branch:

```sh
npm ci
npm run dev
```

Open the local URL printed by Next.js and select **Predict reaction** to run the prefilled bromoethane example. Switch between **2D** and **3D**, select a pathway, and play or scrub the timeline.

### Local chemical names

Install Java 8 or newer and ensure `java -version` works in the terminal that starts Next.js. Install `requirements-naming.txt` in the same Python environment as RDKit. Run `python -m unittest test_local_naming` to check the installation.

All workspaces share a curated name table and a local generator (NISPO). Before displaying a generated name, Chemtat parses it with the OPSIN CLI bundled with py2opsin and compares canonical isomeric SMILES using RDKit. This checks the structure, including specified stereochemistry, without guaranteeing a unique preferred IUPAC name. Typed names also try local OPSIN first. Unsupported structures and unavailable local dependencies can still trigger the existing online lookups. Unresolved structures retain their fallback labels.

For elimination, enter 2-bromobutane (`CC(Br)CC`), select **E1** or **E2** under **Reaction**, then predict. Select an alkene in **Predicted pathway** to inspect its bond-line product or play its animation. E1 shows ionization followed by proton removal. E2 shows concerted anti elimination. These examples cover direct beta elimination from alkyl halides. Regioisomers are listed by connectivity; the viewer does not predict their yields or resolve E/Z ratios. **Compare pathways** includes elimination candidates at high temperature.

In fullscreen, click an atom to look from its position. **Exit atom POV** returns to an overview at the same timeline position. Drag to orbit, right-drag to pan, or scroll to zoom.

The server uses the active environment's `python`. Set `PREDICTOR_PYTHON` to an absolute interpreter path if needed. For a production build, run `npm run build` followed by `npm start` from the repository root, with the Python environment active.

## Plan a reaction route

The active planner searches forward from a starting material to a target. Select conditions or substitution reagents from the library to restrict a conversion. Each step includes a scrubbable view of its atom-mapped conformers.

### Shared chemical library

Search by compound name or synonym across ChEBI and PubChem, or choose **Chemical role** for role annotations. The planner searches its full modeled reagent library by default. Select a condition from a result to restrict the search, or select a substitution reagent to use its structure directly with primary or methyl halides. **Use full library** restores automatic selection. In the predictor, library results can supply the substrate or a nucleophile with one supported donor. Neutral donors form the immediate charged adduct. The model omits subsequent workup.


In the molecule builder, hover, focus, or tap a search result for a structural preview. Drag the result onto an atom, use **Attach to selected atom**, or choose **Start with this structure**. The incoming attachment site can be selected in the preview. The editor supports structures of up to 80 atoms and shows multi-component records in 2D. The predictor and stereochemistry workspaces also have a chemical-library drawer.

**Show ORD examples** searches for records containing the selected structure as an input and displays the recorded input and product structures with a link to each record. Input matches include solvents and catalysts. Source failures are reported separately from empty searches. Online sources require network access; the project's reagent entries, planner rules, and periodic-table search also work offline.

ChEBI structures and annotations are attributed to [ChEBI, CC BY 4.0](https://www.ebi.ac.uk/chebi/about). PubChem records link to their [source-specific data terms](https://pubchem.ncbi.nlm.nih.gov/docs/downloads). Example structures are derived from Open Reaction Database molblocks and attributed to [ORD contributors, CC BY-SA](https://docs.open-reaction-database.org/en/stable/data.html).

The **Route planner** searches up to six steps from a starting material to a target using the reagents you enable. Try *bromoethane* to *ethanoic acid*, or supply *ethanol* as the additional reactant for *ethanoic acid* to *ethyl ethanoate*. Common example names and SMILES work offline. Other IUPAC names use OPSIN. Each step includes an atom-mapped, scrubbable heavy-atom bond-change schematic. Supported SN2 and E2 steps can also open the 3D mechanism for the matching product. The library covers substitution, elimination, oxidation, reduction, hydrogenation, esterification and ester hydrolysis. The search enumerates candidate transformations without predicting experimental selectivity.

For carbon–carbon bond formation, try *bromobenzene* to *biphenyl* with *phenylboronic acid* as the partner and the palladium catalyst/carbonate base reagent enabled.

In the elimination viewer, the **β-H** and **Base** labels follow the transferring hydrogen and accepting atom. Scrub the timeline to compare the Cβ–H and Base–H bonds through transfer.

## Build a substrate

Open **Molecule builder**. Enter a carbon count and start a straight chain (1–80) or a saturated ring (3–80), or select benzene. **Start with** replaces the current molecule. **Attach** adds the chosen chain or ring to the selected atom, or you can drag the Attach button onto another atom. Either operation is one undoable edit. Drag elements or groups from the palette onto a heavy atom in the rotating 3D view. A drop on blank space uses the selected site. You can also select a site and a palette item, then press **Attach**. Drag the background to rotate, use the zoom slider, or hide hydrogens to expose crowded sites. **Close a ring** connects existing atoms. RDKit checks valence before accepting each edit. If 3D coordinates cannot be generated, the builder shows the bond-line structure and retains the site controls.

The editor shows the canonical SMILES and looks up the IUPAC name. A small set of common names works offline. Other names require PubChem or NCI's Chemical Identifier Resolver and may be unavailable for a valid structure. Choose SN1, SN2, E1, E2, or the pathway comparison, then use the molecule in the reaction conditions form.

## Interpreting and checking the results

Click a mechanism percentage or the selected pathway share for its scoring explanation. The percentages distribute heuristic weight over eligible pathways. Only experiments under the specified conditions can establish actual product proportions. A product accessible by two mechanisms may require kinetic or stereochemical evidence to distinguish them.

Run `python -m unittest discover` in the RDKit environment. The complex-substrate checks compare expected isomeric SMILES for benzylic substitution and inversion, cycloalkyl elimination, substituted cyclohexane epimers, allylic dienes and polyene regioisomers. For menthyl chloride the conformer check retains the less substituted alkene. For neomenthyl chloride it also allows the more substituted alkene. Their product ratios and rate difference remain undetermined by this model. [Published cyclohexane example](https://openstax.org/books/organic-chemistry/pages/11-9-the-e2-reaction-and-cyclohexane-conformation)

## What It Does

Given a substrate molecule, this tool predicts whether an SN1 or SN2 reaction 
mechanism is favoured based on key structural and chemical factors including:

- Substrate class (primary, secondary, tertiary)
- Nucleophile strength
- Solvent polarity
- Leaving group ability
- Steric hindrance

The prediction engine encodes established organic chemistry principles into a 
rule-based decision framework, making it a practical educational and analytical 
tool for students and researchers exploring nucleophilic substitution chemistry.

## Motivation

SN1 and SN2 mechanisms are foundational to organic and materials chemistry — 
governing how molecules react, transform, and form new compounds. This project 
was built out of curiosity: to understand whether the decision rules chemists 
apply intuitively could be formalised computationally. The result is a working 
predictor that bridges chemistry knowledge and software engineering.

## Built With

The forward planner can consult an offline index of patent reactions when its
transformation search runs out of candidates. To build the index, activate the
project's RDKit environment and run these commands from this directory.

```sh
python -m pip install duckdb
python patent_reactions.py --download
```

The importer reads the three raw-data splits of the
[USPTO patent reaction dataset](https://huggingface.co/datasets/jablonkagroup/uspto).
It indexes the specified reactants separately from agents and links matches to
the source row. The viewer can also look up an exact step in ORD. Rules and the
patent index work offline. The 3D atom view interpolates aligned structures,
and the dedicated substitution and elimination viewers illustrate mechanism stages.

- **Python** — core programming language
- **RDKit** — open-source cheminformatics library for molecular structure 
  analysis
- **Tkinter** — GUI framework for the interactive interface
- **Jupyter Notebook** — development and documentation environment

## Authors

- JV Shrivarshan

Published February 2026
