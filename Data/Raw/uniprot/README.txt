interpro_kunitz_without_PF00014.tsv
  UniProtKB/Swiss-Prot entries that carry an InterPro Kunitz annotation but no Pfam PF00014
  cross-reference. InterPro entries:
    IPR002223  Pancreatic trypsin inhibitor Kunitz domain (domain; member signatures PF00014,
               SM00131, PS50279, PR00759)
    IPR036880  Pancreatic trypsin inhibitor Kunitz domain superfamily (homologous superfamily;
               CATH-Gene3D 4.10.410.10, SUPERFAMILY SSF57362)
  Source : https://rest.uniprot.org/uniprotkb/stream (format=tsv)
  Query  : (reviewed:true) AND ((xref:interpro-IPR002223) OR (xref:interpro-IPR036880)) NOT (xref:pfam-PF00014)
  Fields : accession,id,protein_name,organism_name,length,xref_interpro,xref_pfam,fragment
  Release: UniProt 2026_04 (04-November-2026), retrieved 27 November 2026
  Result : 12 entries (the same query without "NOT (xref:pfam-PF00014)" returns 410 entries)
  SHA-256: 5344ae5a94469eac76e0d0f344732a0a3e993791b245470f9e6016516f2402ac

Two of the 12 entries (P83605, P84555) are fragments and are not in the evaluation sets, which
contain no fragments; the other 10 are in the negative folds.
The evaluation sets come from release 2026_01. Used only for the label check in
Scripts/interpro_check.py; the evaluation itself is not changed.
