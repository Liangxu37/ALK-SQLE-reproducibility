from pathlib import Path
import json
from rdkit import Chem, rdBase
from rdkit.Chem.Draw import rdMolDraw2D

dest = Path(__file__).resolve().parent / "assets"
records = [
    (
        "squalene",
        638072,
        r"CC(=CCC/C(=C/CC/C(=C/CC/C=C(/CC/C=C(/CCC=C(C)C)\C)\C)/C)/C)C",
    ),
    (
        "oxidosqualene",
        5459811,
        r"CC(=CCC/C(=C/CC/C(=C/CC/C=C(\C)/CC/C=C(\C)/CC[C@H]1C(O1)(C)C)/C)/C)C",
    ),
]
for name, cid, smiles in records:
    mol = Chem.MolFromSmiles(smiles)
    assert mol and mol.GetNumAtoms() in (30, 31)
    draw = rdMolDraw2D.MolDraw2DSVG(330, 85)
    options = draw.drawOptions()
    options.bondLineWidth = 2.7
    options.padding = 0.04
    options.clearBackground = False
    options.setAtomPalette({6: (0.14, 0.29, 0.32), 8: (0.75, 0.22, 0.14)})
    rdMolDraw2D.PrepareAndDrawMolecule(draw, mol)
    draw.FinishDrawing()
    (dest / (name + ".svg")).write_text(draw.GetDrawingText(), encoding="utf-8")
(dest / "reaction_structures.json").write_text(
    json.dumps(
        [
            {
                "component": n,
                "PubChem_CID": cid,
                "source": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
                "isomeric_smiles": s,
                "drawing_software": "RDKit " + rdBase.rdkitVersion,
            }
            for n, cid, s in records
        ],
        indent=2,
    ),
    encoding="utf-8",
)
