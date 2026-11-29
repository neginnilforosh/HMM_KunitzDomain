#!/usr/bin/env bash
# Taxonomic lineage and UniProt domain annotation of the Swiss-Prot entries needed for the
# Swiss-Prot scan (Scripts/swissprot_scan.py): every reviewed entry with a Kunitz annotation
# (Pfam PF00014, InterPro IPR002223 or IPR036880) plus the 52 other entries that received any
# hmmsearch hit in the cross-validation searches.
#
# Needs curl and network access to rest.uniprot.org.
# Usage: bash Scripts/download_lineage.sh      (from anywhere)
set -euo pipefail
cd "$(dirname "$0")/.."
D=Data/Raw/uniprot
mkdir -p "$D"
EXTRA="A1R0C2 A2QRA0 C0HMD5 M1JMQ7 P09759 P0DJ63 P0DM47 P0DV02 P0DV07 P15399 P17726 P19618 P21850
P28693 P29323 P36235 P40500 P49274 P54762 P54763 P56409 P67430 P67431 P71089 P78746 P83603 P83604
P83605 P84554 P84555 P84556 P85039 P85040 Q07494 Q09JW3 Q09JW4 Q0P8J7 Q1ZXI3 Q51845 Q867F4 Q86SD8
Q875I9 Q8CBF3 Q8MVZ2 Q8MVZ3 Q90344 Q91571 Q91736 Q99MG7 Q9DC50 Q9XRX5 W6HZ31"
ACC=$(echo $EXTRA | sed 's/ / OR accession:/g')
QUERY="(reviewed:true) AND ((xref:pfam-PF00014) OR (xref:interpro-IPR002223) OR (xref:interpro-IPR036880) OR accession:$ACC)"
FIELDS="accession,id,protein_name,organism_name,organism_id,lineage,length,fragment,xref_pfam,xref_interpro,ft_domain"
curl -sS --fail -G "https://rest.uniprot.org/uniprotkb/stream" \
  --data-urlencode "query=$QUERY" --data-urlencode "format=tsv" --data-urlencode "fields=$FIELDS" \
  -D "$D/kunitz_lineage.headers.txt" -o "$D/kunitz_lineage.tsv"
{
  echo "kunitz_lineage.tsv"
  echo "  Source : https://rest.uniprot.org/uniprotkb/stream (format=tsv)"
  echo "  Query  : $QUERY"
  echo "  Fields : $FIELDS"
  echo "  Release: $(grep -i '^x-uniprot-release:' "$D/kunitz_lineage.headers.txt" | cut -d' ' -f2- | tr -d '\r') (header X-UniProt-Release), retrieved $(date '+%d %B %Y')"
  echo "  Result : $(($(wc -l < "$D/kunitz_lineage.tsv") - 1)) entries"
  echo "  SHA-256: $(shasum -a 256 "$D/kunitz_lineage.tsv" 2>/dev/null | cut -d' ' -f1 || sha256sum "$D/kunitz_lineage.tsv" | cut -d' ' -f1)"
} | tee "$D/kunitz_lineage_README.txt"
