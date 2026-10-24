# Blind run, known set

Blind run. Each protein was given an id, its sequence and AlphaFold model were stripped of every accession, name and organism, and the stripped files were checked for leftovers before the search. The answer key was read only to mask each protein's own cluster out of the hits and, after the calls were written, to grade them.

Against the main run for the same proteins: 1478 labels in both, 0 only blind, 0 only main, largest difference in the step 6 score 0. Calibrated chances can differ, the blind run refits calibration without these proteins.

12 proteins. Pfam right 12 of 12. EC all four levels right 5 of 7. GO: 11 of 12 have at least one right term in the top five.

| Query | Predicted name | Best hit from | True protein | EC | Pfam | GO top 5 |
|---|---|---|---|---|---|---|
| B01 | Beta-2-microglobulin | diamond, e 6.2e-47 | P61769 Beta-2-microglobulin | no true EC | right | 3/5 |
| B02 | Bifunctional dihydrofolate reductase-thymidylate synthase 2 | phmmer, e 9.1e-30 | P00374 Dihydrofolate reductase | 4/4 | right | 2/5 |
| B03 | Receptor tyrosine-protein kinase erbB-4 | diamond, e 0.0e+00 | P00533 Epidermal growth factor receptor | 3/4 | right | 4/5 |
| B04 | Carbonic anhydrase 14 | diamond, e 7.5e-47 | P00918 Carbonic anhydrase 2 | 4/4 | right | 4/5 |
| B05 | Cellular tumor antigen p53 | diamond, e 1.1e-235 | P04637 Cellular tumor antigen p53 | no true EC | right | 5/5 |
| B06 | Chaperonin GroEL 2 | phmmer, e 6.4e-120 | P0A6F5 Chaperonin GroEL | 4/4 | right | 2/5 |
| B07 | Hemoglobin subunit alpha-1 | diamond, e 9.2e-26 | P69905 Hemoglobin subunit alpha | no true EC | right | 0/5 |
| B08 | Sperm acrosome membrane-associated protein 3 | diamond, e 1.8e-40 | P00698 Lysozyme C | 4/4 | right | 1/5 |
| B09 | Glyceraldehyde-3-phosphate dehydrogenase | diamond, e 4.1e-155 | P04406 Glyceraldehyde-3-phosphate dehydrogenase | 3/4 | right | 1/5 |
| B10 | Serine protease 1 | diamond, e 1.5e-146 | P00760 Serine protease 1 | 4/4 | right | 2/5 |
| B11 | Myoglobin | diamond, e 4.0e-41 | P02144 Myoglobin | no true EC | right | 1/5 |
| B12 | Maltotriose-binding protein | diamond, e 1.0e-35 | P0AEX9 Maltose/maltodextrin-binding periplasmic protein | no true EC | right | 5/5 |

## B01

- Predicted: Beta-2-microglobulin, best hit Q04714 (Mus spretus (Western Mediterranean mouse) (Mus musculus spretus)), diamond, e 6.2e-47
- Best structural hit: P55077 Beta-2-microglobulin (TM 1.00)
- Sequence search after the mask: found hits
- EC: none
- Pfam: PF07654 Immunoglobulin C1-set domain (1.00, foldseek)
- GO: GO:0005576 extracellular region (0.29, diamond); GO:0010038 response to metal ion (0.29, diamond); GO:0006955 immune response (0.21, diamond); GO:0042612 MHC class I protein complex (0.21, diamond); GO:0002503 peptide antigen assembly with MHC class II protein complex (0.06, phmmer)
- Truth: P61769 Beta-2-microglobulin, Homo sapiens. EC none, Pfam PF07654, 43 experimental GO terms
- Verdict: EC no true EC, Pfam right, GO 3/5, same name yes

## B02

- Predicted: Bifunctional dihydrofolate reductase-thymidylate synthase 2, best hit Q05763 (Arabidopsis thaliana (Mouse-ear cress)), phmmer, e 9.1e-30
- Best structural hit: Q9JSQ9 Dihydrofolate reductase (TM 0.92)
- Sequence search after the mask: found hits
- EC: 1.5.1.3 dihydrofolate reductase (0.52, foldseek); 2.1.1.45 thymidylate synthase (0.50, phmmer)
- Pfam: PF00186 Dihydrofolate reductase (0.88, phmmer); PF00303 Thymidylate synthase (0.67, phmmer); PF03959 Serine hydrolase (FSH1) (0.16, diamond)
- GO: GO:0004146 dihydrofolate reductase activity (0.29, diamond); GO:0005829 cytosol (0.29, diamond); GO:0004799 thymidylate synthase activity (0.28, phmmer); GO:0006231 dTMP biosynthetic process (0.28, phmmer); GO:0006730 one-carbon metabolic process (0.28, phmmer)
- Truth: P00374 Dihydrofolate reductase, Homo sapiens. EC 1.5.1.3, Pfam PF00186, 16 experimental GO terms
- Verdict: EC 4/4, Pfam right, GO 2/5, same name no

## B03

- Predicted: Receptor tyrosine-protein kinase erbB-4, best hit Q15303 (Homo sapiens (Human)), diamond, e 0.0e+00
- Best structural hit: P42681 Tyrosine-protein kinase TXK (TM 0.96)
- Sequence search after the mask: found hits
- EC: 2.7.10.2 non-specific protein-tyrosine kinase (0.53, foldseek); 2.7.10.1 receptor protein-tyrosine kinase (0.52, diamond)
- Pfam: PF14843 Growth factor receptor domain IV (0.88, phmmer); PF07714 Protein tyrosine and serine/threonine kinase (0.85, foldseek); PF00757 Furin-like cysteine rich region (0.67, phmmer)
- GO: GO:0005524 ATP binding (0.29, diamond); GO:0004714 transmembrane receptor protein tyrosine kinase activity (0.29, diamond); GO:0043235 signaling receptor complex (0.28, phmmer); GO:0005886 plasma membrane (0.28, phmmer); GO:0007169 cell surface receptor protein tyrosine kinase signaling pathway (0.28, phmmer)
- Truth: P00533 Epidermal growth factor receptor, Homo sapiens. EC 2.7.10.1, Pfam PF00757;PF01030;PF07714;PF14843;PF21314, 68 experimental GO terms
- Verdict: EC 3/4, Pfam right, GO 4/5, same name no

## B04

- Predicted: Carbonic anhydrase 14, best hit Q9WVT6 (Mus musculus (Mouse)), diamond, e 7.5e-47
- Best structural hit: Q9WVT6 Carbonic anhydrase 14 (TM 0.95)
- Sequence search after the mask: found hits
- EC: 4.2.1.1 carbonic anhydrase (0.43, phmmer)
- Pfam: PF00194 Eukaryotic-type carbonic anhydrase (0.88, phmmer)
- GO: GO:0004089 carbonate dehydratase activity (0.29, diamond); GO:0008270 zinc ion binding (0.29, diamond); GO:0005886 plasma membrane (0.28, phmmer); GO:0016020 membrane (0.21, diamond); GO:0016323 basolateral plasma membrane (0.21, diamond)
- Truth: P00918 Carbonic anhydrase 2, Homo sapiens. EC 4.2.1.1, Pfam PF00194, 11 experimental GO terms
- Verdict: EC 4/4, Pfam right, GO 4/5, same name no

## B05

- Predicted: Cellular tumor antigen p53, best hit O36006 (Marmota monax (Woodchuck)), diamond, e 1.1e-235
- Best structural hit: Q29480 Cellular tumor antigen p53 (TM 0.83)
- Sequence search after the mask: found hits
- EC: none
- Pfam: PF00870 P53 DNA-binding domain (0.88, phmmer); PF07710 P53 tetramerisation motif (0.33, phmmer); PF08563 P53 transactivation motif (0.18, phmmer)
- GO: GO:0000978 RNA polymerase II cis-regulatory region sequence-specific DNA binding (0.29, diamond); GO:0000981 DNA-binding transcription factor activity, RNA polymerase II-specific (0.29, diamond); GO:0006974 DNA damage response (0.29, diamond); GO:0005634 nucleus (0.29, diamond); GO:0005737 cytoplasm (0.29, diamond)
- Truth: P04637 Cellular tumor antigen p53, Homo sapiens. EC none, Pfam PF00870;PF07710;PF08563;PF18521, 107 experimental GO terms
- Verdict: EC no true EC, Pfam right, GO 5/5, same name yes

## B06

- Predicted: Chaperonin GroEL 2, best hit P59698 (Chlamydia caviae (strain ATCC VR-813 / DSM 19441 / 03DC25 / GPIC) (Chlamydophila caviae)), phmmer, e 6.4e-120
- Best structural hit: P61491 Chaperonin GroEL (TM 1.00)
- Sequence search after the mask: found hits
- EC: 5.6.1.7 chaperonin ATPase (0.53, foldseek)
- Pfam: PF00118 TCP-1/cpn60 chaperonin family (1.00, foldseek)
- GO: GO:0005524 ATP binding (0.29, diamond); GO:0042026 protein refolding (0.29, diamond); GO:0140662 ATP-dependent protein folding chaperone (0.29, diamond); GO:0005737 cytoplasm (0.28, phmmer); GO:0009507 chloroplast (0.06, phmmer)
- Truth: P0A6F5 Chaperonin GroEL, Escherichia coli (strain K12). EC 5.6.1.7, Pfam PF00118, 11 experimental GO terms
- Verdict: EC 4/4, Pfam right, GO 2/5, same name no

## B07

- Predicted: Hemoglobin subunit alpha-1, best hit P18979 (Saara hardwickii (Indian spiny-tailed lizard) (Uromastyx hardwickii)), diamond, e 9.2e-26
- Best structural hit: P29627 Hemoglobin subunit beta-Z (TM 0.97)
- Sequence search after the mask: found hits
- EC: 1.11.1.- (0.27, foldseek); 1.7.-.- (0.27, foldseek); 1.14.12.- (0.12, phmmer)
- Pfam: PF00042 Globin (1.00, foldseek)
- GO: GO:0019825 oxygen binding (0.29, diamond); GO:0020037 heme binding (0.29, diamond); GO:0004601 peroxidase activity (0.24, foldseek); GO:0005344 oxygen carrier activity (0.24, foldseek); GO:0005506 iron ion binding (0.21, diamond)
- Truth: P69905 Hemoglobin subunit alpha, Homo sapiens. EC none, Pfam PF00042, 13 experimental GO terms
- Verdict: EC no true EC, Pfam right, GO 0/5, same name no

## B08

- Predicted: Sperm acrosome membrane-associated protein 3, best hit Q8IXA5 (Homo sapiens (Human)), diamond, e 1.8e-40
- Best structural hit: Q9D9X8 Sperm acrosome membrane-associated protein 3 (TM 0.97)
- Sequence search after the mask: found hits
- EC: 3.2.1.17 lysozyme (0.04, phmmer)
- Pfam: PF00062 C-type lysozyme/alpha-lactalbumin family (0.88, phmmer)
- GO: GO:0002080 acrosomal membrane (0.29, diamond); GO:0007342 fusion of sperm to egg plasma membrane involved in single fertilization (0.29, diamond); GO:0036126 sperm flagellum (0.29, diamond); GO:0003796 lysozyme activity (0.28, phmmer); GO:0001669 acrosomal vesicle (0.20, foldseek)
- Truth: P00698 Lysozyme C, Gallus gallus. EC 3.2.1.17, Pfam PF00062, 8 experimental GO terms
- Verdict: EC 4/4, Pfam right, GO 1/5, same name no

## B09

- Predicted: Glyceraldehyde-3-phosphate dehydrogenase, best hit O57672 (Meleagris gallopavo (Wild turkey)), diamond, e 4.1e-155
- Best structural hit: O57672 Glyceraldehyde-3-phosphate dehydrogenase (TM 1.00)
- Sequence search after the mask: found hits
- EC: 1.2.1.13 glyceraldehyde-3-phosphate dehydrogenase (NADP(+)) (phosphorylating) (0.27, foldseek); 1.2.1.12 glyceraldehyde-3-phosphate dehydrogenase (phosphorylating) (0.14, foldseek); 2.6.99.- (0.14, foldseek)
- Pfam: PF02800 Glyceraldehyde 3-phosphate dehydrogenase, C-terminal domain (1.00, foldseek); PF00044 Glyceraldehyde 3-phosphate dehydrogenase, NAD binding domain (0.67, phmmer); PF02672 CP12 domain (0.09, phmmer)
- GO: GO:0051287 NAD binding (0.29, diamond); GO:0019253 reductive pentose-phosphate cycle (0.28, phmmer); GO:0047100 glyceraldehyde-3-phosphate dehydrogenase (NADP+) (phosphorylating) activity (0.28, phmmer); GO:0006006 glucose metabolic process (0.28, phmmer); GO:0050661 NADP binding (0.28, phmmer)
- Truth: P04406 Glyceraldehyde-3-phosphate dehydrogenase, Homo sapiens. EC 1.2.1.12, Pfam PF00044;PF02800, 23 experimental GO terms
- Verdict: EC 3/4, Pfam right, GO 1/5, same name yes

## B10

- Predicted: Serine protease 1, best hit P06871 (Canis lupus familiaris (Dog) (Canis familiaris)), diamond, e 1.5e-146
- Best structural hit: P07477 Serine protease 1 (TM 1.00)
- Sequence search after the mask: found hits
- EC: 3.4.21.4 trypsin (0.52, diamond); 3.4.21.35 tissue kallikrein (0.11, foldseek); 3.4.21.- (0.08, phmmer)
- Pfam: PF00089 Trypsin (1.00, foldseek); PF00057 Low-density lipoprotein receptor domain class A (0.18, phmmer)
- GO: GO:0004252 serine-type endopeptidase activity (0.29, diamond); GO:0005576 extracellular region (0.29, diamond); GO:0006508 proteolysis (0.29, diamond); GO:0005509 calcium ion binding (0.21, diamond); GO:0030574 collagen catabolic process (0.14, diamond)
- Truth: P00760 Serine protease 1, Bos taurus. EC 3.4.21.4, Pfam PF00089, 5 experimental GO terms
- Verdict: EC 4/4, Pfam right, GO 2/5, same name yes

## B11

- Predicted: Myoglobin, best hit Q7M3C1 (Ailuropoda melanoleuca (Giant panda)), diamond, e 4.0e-41
- Best structural hit: Q575T0 Cytoglobin-1 (TM 0.96)
- Sequence search after the mask: found hits
- EC: 1.11.1.- (0.39, phmmer); 1.7.-.- (0.39, phmmer); 1.14.12.- (0.16, diamond)
- Pfam: PF00042 Globin (0.88, phmmer)
- GO: GO:0019825 oxygen binding (0.29, diamond); GO:0020037 heme binding (0.29, diamond); GO:0005506 iron ion binding (0.28, phmmer); GO:0019430 removal of superoxide radicals (0.28, phmmer); GO:0015671 oxygen transport (0.28, phmmer)
- Truth: P02144 Myoglobin, Homo sapiens. EC none, Pfam PF00042, 7 experimental GO terms
- Verdict: EC no true EC, Pfam right, GO 1/5, same name yes

## B12

- Predicted: Maltotriose-binding protein, best hit P58300 (Pyrococcus furiosus (strain ATCC 43587 / DSM 3638 / JCM 8422 / Vc1)), diamond, e 1.0e-35
- Best structural hit: Q9V297 Maltotriose-binding protein (TM 0.83)
- Sequence search after the mask: found hits
- EC: none
- Pfam: PF01547 Bacterial extracellular solute-binding protein (0.50, foldseek); PF13416 Bacterial extracellular solute-binding protein (0.16, diamond)
- GO: GO:0015768 maltose transport (0.21, foldseek); GO:0042956 maltodextrin transmembrane transport (0.21, foldseek); GO:0055052 ATP-binding cassette (ABC) transporter complex, substrate-binding subunit-containing (0.21, foldseek); GO:1901982 maltose binding (0.21, foldseek); GO:0042597 periplasmic space (0.14, diamond)
- Truth: P0AEX9 Maltose/maltodextrin-binding periplasmic protein, Escherichia coli (strain K12). EC none, Pfam PF01547, 13 experimental GO terms
- Verdict: EC no true EC, Pfam right, GO 5/5, same name no
