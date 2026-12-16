# Chemtat

**A habitat for organic chemistry**

Chemtat is an interactive web app for learning organic chemistry. Build a molecule, compare its isomers, predict how it might react and follow the bonds that change in 3D. When you have a synthesis in mind, you can test your own method before looking at the planner's suggestions.

[Run locally](#run-locally) · [Try a conversion](#try-a-conversion) · [Explore the workspaces](#explore-the-workspaces) · [Check the installation](#check-the-installation)

## Run locally

Use Node.js 22.16 or later, npm, Conda and Java 8 or later. Java runs the local OPSIN name parser. The Next.js server starts Python workers for RDKit calculations, so keep the Python environment active in the terminal where you start the app.

```sh
git clone https://github.com/IconixSh/Chemtat-Organic-Chemistry-Tool.git
cd Chemtat-Organic-Chemistry-Tool
conda create -n chemtat -c conda-forge python=3.13 rdkit numpy pip
conda activate chemtat
python -m pip install -r requirements-naming.txt
npm ci
npm run dev
```

Open [localhost:3000](http://localhost:3000) or the address printed by Next.js. If you already have a checkout, run the setup commands from the folder containing `package.json`. On later visits, activate the environment and run `npm run dev`.

For a production build on the local machine, run these commands from the same folder.

```sh
npm run build
npm start -- --hostname 127.0.0.1 --port 3014
```

Open [127.0.0.1:3014](http://127.0.0.1:3014). If the server picks up a different Python installation, set `PREDICTOR_PYTHON` to the absolute path of the environment's interpreter before starting Next.js. In PowerShell, run `$env:PREDICTOR_PYTHON = (Get-Command python).Source` after activating Conda.

## Try a conversion

Can you turn **bromoethane into ethanoic acid**? Try a route that starts with elimination.

1. Open **Organic synthesis → Organic Conversions**. Enter `bromoethane` as the starting material and `ethanoic acid` as the target. Leave **Reagents (All)** selected and allow at least three steps.
2. Select **Find route**. Compare the recommended sequence with the alternatives, then select **Check my method**.
3. Search for `alcoholic NaOH`, choose **Alcoholic sodium hydroxide** and select **Check method**. You can also group sodium hydroxide and ethanol in the same step.
4. Chemtat predicts ethene. It keeps this step and can suggest how to continue from ethene to the target. Select a suggested step to open its part of the 3D timeline. Use **Show my attempt** to return to your original work.

| Step | Modelled condition | Product | What changes |
| --- | --- | --- | --- |
| 1 | Alcoholic sodium hydroxide | Ethene | Elimination forms a carbon–carbon double bond. |
| 2 | Water and dilute sulfuric acid | Ethanol | Hydration adds H and OH across the double bond. |
| 3 | Excess acidified potassium dichromate under reflux | Ethanoic acid | Oxidation converts the primary alcohol into a carboxylic acid. |

Now change the first condition to **aqueous sodium hydroxide**. The model predicts substitution to give ethanol directly, shortening this route by one step. Comparing these routes illustrates why the solvent matters. Substitution and elimination can compete.

## Explore the workspaces

### Organic synthesis

- **Organic Conversions** searches forward from a starting material to a target. Supply a coupling partner when needed and choose a maximum of one to six steps. The planner ranks routes by length and favours common textbook conditions. Compare alternative routes, select a reaction arrow to see the product and rationale, or switch to an available alternative reagent.
- **Check my method** evaluates your steps in order. If several products are possible, choose one to continue. For an incomplete method, Chemtat looks for a continuation from the longest usable sequence of your steps. It can also flag when you reached the target early. Suggestions respect the planner's step and reagent limits and appear separately from your submitted method.
- **Make a reaction** predicts products without requiring a target. Enter a starting material and an optional second molecule. Group reagents that act together, add separate steps for later operations, drag steps to reorder them, and use **Done** to collapse a step for later editing.
- **Reagent libraries** open below the scheme. Click a supported result to add it or drag a structure into a molecule field. In Organic Conversions, selecting reagents narrows the search. Remove all selections to restore the full modelled library.
- **3D playback** follows the sequence through intermediates. Scrub the timeline, pause between stages, and select highlighted reagent names or formulas to locate their atoms. Supported substitution and elimination steps play inline. Dedicated animations also illustrate transformations such as Grignard formation and workup.

### Substitution / elimination

Compare **SN1, SN2, E1 and E2**, or select a mechanism. Start with the prefilled bromoethane example. Live bond-line drawings update as you enter the substrate, nucleophile and solvent.

- Review automatic nucleophile and base strength estimates, the selected solvent's dielectric constant and the temperature setting. A bulky base may remove a proton more readily than it can approach a crowded carbon.
- Select a percentage to switch pathways and read the explanation. Expand the rate trends to compare carbocation stability and steric hindrance.
- Switch between 2D products, 3D playback and bond orbitals. Pause at the SN2 transition state to compare forming and breaking bonds, or inspect the carbocation and possible attack directions in SN1.
- Try `2-bromobutane` for elimination. Follow the transfer of the beta hydrogen to the base and inspect the possible alkene products. Major and minor products are identified where the model can distinguish them.

### Molecule builder

Start with a chain, ring, benzene or a molecule from search. Select an atom in the 3D view, then search for an atom or functional group and attach it. You can also drag a fragment onto a site, close a ring or undo an edit. The builder checks valence and explains invalid attachments.

Inspect the structure and its name, toggle hydrogens or explore bond orbitals. Choose a destination and click the arrow below it. In the destination workspace, click a highlighted field to insert the molecule.

### Molecule search

Look up a compound by name or synonym, or search by chemical role. Inspect its structure, formula, molar mass, available source records and supported reaction roles. Send it to another workspace, or start with it in the builder and attach it to an existing molecule when appropriate.

### Isomerism

- **Stereochemistry** compares two structures or finds a mirror image. Align and overlay the models to inspect differences. Examples cover enantiomers, diastereomers, cis/trans isomers and conformers.
- **Structural isomerism** groups alternatives by chain, position and functional group. Explore tautomers separately. **A-level** mode preserves aromatic ring systems and filters selected strained or additional rings. **Advanced** explores a broader set of theoretical structures. Partial searches are labelled.
- **Optical rotation** uses menthol and neomenthol examples. Select equipment labels for definitions, inspect the sample molecule and rotate the analyser to see the screen intensity change. The demonstration uses reference rotations. The direction and magnitude of rotation must be established experimentally.

### Named reactions

Search for a reaction such as `Grignard`. Inspect the reaction scheme, reagent formulas and explanation. Where a planner example is available, open it in Organic synthesis to explore the steps.

## Working with the 3D views

Drag to rotate, scroll or pinch to zoom, and use pan mode to move across a model. The controls fold away to leave more space. In the substitution and elimination viewer, select an atom to enter its viewpoint and use **Exit atom POV** to return to the molecule. The fullscreen control expands the viewer independently of playback.

## How to interpret results

Chemtat is a teaching model. Mechanism percentages are relative weights based on rules. Actual product proportions and rates require experiments. A successful method check means the model reached the specified target, including any stereochemistry it checks. It does not establish yield, selectivity, safety or experimental feasibility.

The planner searches a bounded set of transformations. A missing route can reflect a search limit or a reaction outside the catalogue. Some animations illustrate specific mechanistic stages, while others interpolate mapped structures. Orbital shapes, electron clouds and timing are schematic.

## Chemistry data and naming

The interface uses Next.js, React and Three.js. Python workers use RDKit and NumPy for molecular graphs, conformers and reaction modelling.

- Common names and reaction rules are available locally. Chemtat checks locally generated NISPO names by parsing them with OPSIN and comparing the resulting structure with RDKit. A successful check does not guarantee a unique preferred IUPAC name. Many molecule fields also accept SMILES.
- Online lookups can supplement local names and structures. Chemical search uses [ChEBI](https://www.ebi.ac.uk/chebi/about) under CC BY 4.0 and [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/downloads) under its source-specific terms. A searchable record may have no supported reaction role.
- An optional local index supports exact precedent lookup using the [USPTO patent reaction dataset](https://huggingface.co/datasets/jablonkagroup/uspto). To build it, run `python -m pip install duckdb` followed by `python patent_reactions.py --download`. The standard planner works without this download.

## Check the installation

Run these commands from the repository root with the environment active.

```sh
java -version
python -c "import numpy, rdkit"
python -m unittest test_local_naming
python -m unittest discover
npm run build
```

For focused checks of synthesis suggestions, reaction animation and chemical search, run `python -m unittest test_route_options test_route_motion test_chemical_library`.

## Project files

| Location | Purpose |
| --- | --- |
| [app/](app/) | Workspaces, molecular viewers and Next.js API routes |
| [route_planner.py](route_planner.py) | Forward prediction, route ranking and method checks |
| [route_rules.json](route_rules.json) and [reagent_components.json](reagent_components.json) | Transformation rules and individual reagents |
| [chemical_library.py](chemical_library.py) and [library_entries.json](library_entries.json) | Chemical search and local reagent records |
| [named_reactions.json](named_reactions.json) | Named reaction examples |
| [mainsn1sn2.ipynb](mainsn1sn2.ipynb) | Original predictor notebook |

Created by JV Shrivarshan. Released under the [MIT License](LICENSE).
