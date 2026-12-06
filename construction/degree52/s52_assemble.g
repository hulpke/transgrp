# Removes repeated pair groups using the labels, collects all families and
# writes OUT/all_n52.g.  usage: LW_M:=m;; Read("s52_assemble.g");
Read("d52lib.g");;
n:=52;; fam:=rec();;
LABELS:=[];;
for r in [0..LW_M-1] do Read(Concatenation(OUT,"/labels_",String(r),".g")); od;
own:=List(LABELS,x->x[2]);; sets:=List(LABELS,x->x[3]);;
# every label is the own label of a candidate with the same label set
Assert(0,ForAll([1..Length(LABELS)],i->ForAll(sets[i],l->l in own and sets[Position(own,l)]=sets[i])));
drop:=Set(Filtered(own,l->l<>Minimum(sets[Position(own,l)])));;
fam.P:=[];;
for hi in [1..96] do
  L:=T50Load(Concatenation(OUT,"/binary_n26_h",String(hi),".g"));
  for i in [1..Length(L)] do if not [hi,i] in drop then Add(fam.P,L[i]); fi; od;
od;;
grp:=[];;
for hi in Filtered([1..96],i->not ForAny(AllBlocks(TransitiveGroup(26,i)),b->Length(b)=2)) do
  Append(grp,Filtered(T50Load(Concatenation(OUT,"/two_blocks_n26_l",String(hi),".g")),
    g->not T52HasBlocks(g,[2]) and T52NrSystems(g,26)=1));
od;;
fam.T:=Concatenation(grp,T50Load(Concatenation(OUT,"/T_multi.g")));;
fam.F:=T52Dedupe(T50Load(Concatenation(OUT,"/fours_p13.g")),4,n);;
fam.Q:=T52Dedupe(T50Load(Concatenation(OUT,"/Q_p13_raw.g")),13,n);;
fam.prim:=List([1..NrPrimitiveGroups(n)],i->PrimitiveGroup(n,i));;
Print("COUNTS 52: P ",Length(fam.P)," T ",Length(fam.T)," F ",Length(fam.F),
  " Q ",Length(fam.Q)," prim ",Length(fam.prim)," total ",
  Sum(RecNames(fam),r->Length(fam.(r))),"\n");
T50Dump(Concatenation(OUT,"/all_n52.g"),Concatenation(fam.P,fam.T,fam.F,fam.Q,fam.prim),n);
QUIT;
