# usage: P4:=p;; OUT:="dir";; Read("run4p.g");
Read("d52lib.g");;
p:=P4;; n:=4*p;; out:=OUT;;
fam:=rec();;
# P: pairs
grp:=[];;
for hi in [1..NrTransitiveGroups(2*p)] do
  f:=Concatenation(out,"/binary_n",String(2*p),"_h",String(hi),".g");
  if IsExistingFile(f) then Append(grp,T50Load(f));
  else Append(grp,T52BinaryLin(2*p,hi,out));fi;
od;;
fam.P:=T52Dedupe(grp,2,n);;
# T: two blocks of size 2p, no pairs
grp:=[];;
for hi in [1..NrTransitiveGroups(2*p)] do
  Append(grp,Filtered(T50TwoBlocks(2*p,hi,out),g->not T52HasBlocks(g,[2])));
od;;
fam.T:=T52Dedupe(grp,2*p,n);;
# F: blocks of size 4
fam.F:=T52Dedupe(T52Fours(p,out),4,n);;
# Q: blocks of size p, top A4 or S4
grp:=[];;
sis:=Filtered([1..NrPrimitiveGroups(p)],i->not IsSolvableGroup(PrimitiveGroup(p,i))
  and Socle(PrimitiveGroup(p,i))=PrimitiveGroup(p,i));;
for hi in [4,5] do
  Append(grp,T50Affine(p,4,hi,out,[2,4,2*p]));
  for si in sis do Append(grp,T52Simple(p,4,si,hi,out,[2,4,2*p]));od;
od;;
fam.Q:=T52Dedupe(grp,p,n);;
fam.prim:=List([1..NrPrimitiveGroups(n)],i->PrimitiveGroup(n,i));;
Print("COUNTS p=",p,": P ",Length(fam.P)," T ",Length(fam.T)," F ",Length(fam.F),
  " Q ",Length(fam.Q)," prim ",Length(fam.prim)," total ",
  Sum(RecNames(fam),r->Length(fam.(r))),"\n");
all:=Concatenation(fam.P,fam.T,fam.F,fam.Q,fam.prim);;
T50Dump(Concatenation(out,"/all_n",String(n),".g"),all,n);
