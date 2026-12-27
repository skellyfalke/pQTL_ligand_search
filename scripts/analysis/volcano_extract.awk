# One pass over a receptor's summary-stats BED. Emits three point sets as
# Beta, -log10(P), ImpMAF: per-ligand window, receptor cis-window, and a
# deterministic ~BGFRAC sample of everything else.
# Params: -v SPECS="lig|chr|start|stop;..." -v CIS="chr|start|stop"
#         -v OUT=dir -v REC=token -v BGFRAC=0.02
BEGIN{
  FS="\t"; OFS="\t"
  n=split(SPECS,S,";")
  for(j=1;j<=n;j++){ split(S[j],a,"|")
    ln[j]=a[1]; lc[j]=a[2]; ls[j]=a[3]+0; lt[j]=a[4]+0
    f[j]=OUT "/" REC "__" ln[j] "__fg.tsv"; printf "" > f[j] }
  split(CIS,C,"|"); cc=C[1]; cs=C[2]+0; ce=C[3]+0
  fcis=OUT "/" REC "__cis.tsv"; fbg=OUT "/" REC "__bg.tsv"
  printf "" > fcis; printf "" > fbg
  srand(42); step=int(1/BGFRAC)
}
NR==1{next}
{
  b=$7; m=$9; maf=$12; c=$1; p=$2+0
  if(b=="" || m=="" || maf=="" || maf+0<=0) next
  hit=0
  for(j=1;j<=n;j++) if(c==lc[j] && p>=ls[j] && p<=lt[j]){ print b,m,maf >> f[j]; hit=1 }
  if(hit) next
  if(c==cc && p>=cs && p<=ce){ print b,m,maf >> fcis; next }
  if(++k % step == 0) print b,m,maf >> fbg
}
