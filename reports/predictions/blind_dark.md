# Blind run, dark set

Blind run. Each protein was given an id, its sequence and AlphaFold model were stripped of every accession, name and organism, and the stripped files were checked for leftovers before the search. The answer key was read only to mask each protein's own cluster out of the hits and, after the calls were written, to grade them.

Against the main run for the same proteins: 298 labels in both, 0 only blind, 0 only main, largest difference in the step 6 score 0. Calibrated chances can differ, the blind run refits calibration without these proteins.

| Query | Predicted name | Best hit from |
|---|---|---|
| B01 | no hit survived | - |
| B02 | Protein anoxia up-regulated | diamond, e 2.4e-07 |
| B03 | Protein dct-5 | diamond, e 7.2e-18 |
| B04 | Probable trafficking protein particle complex subunit 13 homolog | foldseek, TM 0.27, e 7.8e-02 |
| B05 | DNA polymerase sliding clamp 2 | foldseek, TM 0.86, e 1.3e-14 |
| B06 | Transcription factor E2F8 | foldseek, TM 0.14, e 7.2e-02 |
| B07 | no hit survived | - |
| B08 | Protein Abitram | diamond, e 1.2e-12 |
| B09 | Probable DNA polymerase sliding clamp | phmmer, e 5.0e-28 |
| B10 | no hit survived | - |
| B11 | no hit survived | - |
| B12 | BICD family-like cargo adapter 2 | foldseek, TM 0.20, e 6.0e-02 |

## B01

- Predicted: no hit survived
- Sequence search after the mask: nothing
- EC: none
- Pfam: none
- GO: none

## B02

- Predicted: Protein anoxia up-regulated, best hit C0HK95 (Drosophila melanogaster (Fruit fly)), diamond, e 2.4e-07
- Sequence search after the mask: found hits
- EC: none
- Pfam: PF29112 CG45076 helix-turn-helix domain (0.18, diamond); PF29126 CG45076 Coiled-coil (0.18, diamond); PF29163 Anoxia up-regulated protein (0.18, diamond)
- GO: GO:0034059 response to anoxia (0.17, diamond)

## B03

- Predicted: Protein dct-5, best hit A8WUE9 (Caenorhabditis briggsae), diamond, e 7.2e-18
- Best structural hit: A8WUE9 Protein dct-5 (TM 0.86)
- Sequence search after the mask: found hits
- EC: none
- Pfam: PF17266 Family of unknown function (DUF5332) (0.89, phmmer)
- GO: GO:0016020 membrane (0.31, phmmer); GO:0050829 defense response to Gram-negative bacterium (0.31, phmmer)

## B04

- Predicted: Probable trafficking protein particle complex subunit 13 homolog, best hit Q95TN1 (Drosophila melanogaster (Fruit fly)), foldseek, TM 0.27, e 7.8e-02
- Best structural hit: Q95TN1 Probable trafficking protein particle complex subunit 13 homolog (TM 0.27)
- Sequence search after the mask: nothing
- EC: none
- Pfam: PF00047 Immunoglobulin domain (0.00, foldseek); PF00129 Class I Histocompatibility antigen, domains alpha 1 and 2 (0.00, foldseek); PF06159 Trafficking protein particle complex subunit 13, N-terminal (0.00, foldseek)
- GO: GO:0002250 adaptive immune response (0.03, foldseek); GO:0002429 immune response-activating cell surface receptor signaling pathway (0.03, foldseek); GO:0002695 negative regulation of leukocyte activation (0.03, foldseek); GO:0005794 Golgi apparatus (0.03, foldseek); GO:0005886 plasma membrane (0.03, foldseek)

## B05

- Predicted: DNA polymerase sliding clamp 2, best hit Q975M2 (Sulfurisphaera tokodaii (strain DSM 16993 / JCM 10545 / NBRC 100140 / 7) (Sulfolobus tokodaii)), foldseek, TM 0.86, e 1.3e-14
- Best structural hit: Q975M2 DNA polymerase sliding clamp 2 (TM 0.86)
- Sequence search after the mask: nothing
- EC: none
- Pfam: PF00705 Proliferating cell nuclear antigen, N-terminal domain (0.80, foldseek); PF02747 Proliferating cell nuclear antigen, C-terminal domain (0.80, foldseek)
- GO: GO:0003677 DNA binding (0.24, foldseek); GO:0006272 leading strand elongation (0.24, foldseek); GO:0006275 regulation of DNA replication (0.24, foldseek); GO:0030337 DNA polymerase processivity factor activity (0.24, foldseek); GO:0005634 nucleus (0.14, foldseek)

## B06

- Predicted: Transcription factor E2F8, best hit A0AVK6 (Homo sapiens (Human)), foldseek, TM 0.14, e 7.2e-02
- Best structural hit: A0AVK6 Transcription factor E2F8 (TM 0.14)
- Sequence search after the mask: nothing
- EC: none
- Pfam: PF01545 Cation efflux transmembrane domain (0.00, foldseek); PF02319 E2F/DP family winged-helix DNA-binding domain (0.00, foldseek); PF03759 PRONE (Plant-specific Rop nucleotide exchanger) (0.00, foldseek)
- GO: GO:0005737 cytoplasm (0.03, foldseek); GO:0005634 nucleus (0.03, foldseek); GO:0005886 plasma membrane (0.03, foldseek); GO:0005085 guanyl-nucleotide exchange factor activity (0.02, foldseek); GO:0000987 cis-regulatory region sequence-specific DNA binding (0.00, foldseek)

## B07

- Predicted: no hit survived
- Sequence search after the mask: nothing
- EC: none
- Pfam: none
- GO: none

## B08

- Predicted: Protein Abitram, best hit Q9NX38 (Homo sapiens (Human)), diamond, e 1.2e-12
- Best structural hit: Q9NX38 Protein Abitram (TM 0.89)
- Sequence search after the mask: found hits
- EC: none
- Pfam: PF01597 Glycine cleavage H-protein (0.86, foldseek)
- GO: GO:0003785 actin monomer binding (0.31, phmmer); GO:0005634 nucleus (0.31, phmmer); GO:0016607 nuclear speck (0.31, phmmer); GO:0030027 lamellipodium (0.31, phmmer); GO:0030425 dendrite (0.31, phmmer)

## B09

- Predicted: Probable DNA polymerase sliding clamp, best hit Q7T6Y0 (Acanthamoeba polyphaga mimivirus (APMV)), phmmer, e 5.0e-28
- Best structural hit: O29912 DNA polymerase sliding clamp (TM 0.83)
- Sequence search after the mask: found hits
- EC: none
- Pfam: PF00705 Proliferating cell nuclear antigen, N-terminal domain (0.89, phmmer); PF02747 Proliferating cell nuclear antigen, C-terminal domain (0.89, phmmer)
- GO: GO:0003677 DNA binding (0.31, phmmer); GO:0005634 nucleus (0.31, phmmer); GO:0006275 regulation of DNA replication (0.31, phmmer); GO:0006298 mismatch repair (0.31, phmmer); GO:0030337 DNA polymerase processivity factor activity (0.31, phmmer)

## B10

- Predicted: no hit survived
- Sequence search after the mask: nothing
- EC: none
- Pfam: none
- GO: none

## B11

- Predicted: no hit survived
- Sequence search after the mask: nothing
- EC: none
- Pfam: none
- GO: none

## B12

- Predicted: BICD family-like cargo adapter 2, best hit Q8CHW5 (Mus musculus (Mouse)), foldseek, TM 0.20, e 6.0e-02
- Best structural hit: Q8CHW5 BICD family-like cargo adapter 2 (TM 0.20)
- Sequence search after the mask: nothing
- EC: none
- Pfam: PF00536 SAM domain (Sterile alpha motif) (0.06, foldseek); PF07647 SAM domain (Sterile alpha motif) (0.06, foldseek); PF25526 Liprin-alpha-like coiled coil domain 2 (0.06, foldseek)
- GO: GO:0001669 acrosomal vesicle (0.03, foldseek); GO:0005737 cytoplasm (0.03, foldseek); GO:0005829 cytosol (0.03, foldseek); GO:0005875 microtubule associated complex (0.03, foldseek); GO:0005925 focal adhesion (0.03, foldseek)
