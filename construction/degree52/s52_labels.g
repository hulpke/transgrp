# Labels of the pair groups with several pair systems, those with index
# j mod LW_M = LW_R.  usage: LW_R:=r;; LW_M:=m;; Read("s52_labels.g");
Read("d52lib.g");;
grp:=[];;
for hi in [1..96] do
  L:=T50Load(Concatenation(OUT,"/binary_n26_h",String(hi),".g"));
  for i in [1..Length(L)] do Add(grp,[[hi,i],L[i]]); od;
od;;
multi:=Filtered(grp,x->T52NrSystems(x[2],2)>1);;
fn:=Concatenation(OUT,"/labels_",String(LW_R),".g");;
LABELS:=[];;
if IsExistingFile(fn) then Read(fn);fi;
for j in Filtered([1..Length(multi)],j->j mod LW_M=LW_R and not j in List(LABELS,x->x[1])) do
  l:=T52AllLabels(multi[j][2],OUT);
  Assert(0,multi[j][1] in l);
  AppendTo(fn,"Add(LABELS,[",j,",",multi[j][1],",",l,"]);\n");
od;
Print("LABELS DONE\n");
QUIT;
