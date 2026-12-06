# Z/mZ-valued cocycles from a presentation, modulo coboundaries and kernel lifts.
T50CyclicPresentation:=function(h,n)
local hg,iso,f,fg,rels,nd,coeffs,word,F,a,i,sgn,P;
  hg:=GeneratorsOfGroup(h);iso:=IsomorphismFpGroupByGenerators(h,hg);f:=Image(iso);fg:=GeneratorsOfGroup(f);
  Assert(1,Length(fg)=Length(hg) and ForAll([1..Length(hg)],i->Image(iso,hg[i])=fg[i]));
  nd:=n*Length(hg);coeffs:=[];
  for word in RelatorsOfFpGroup(f) do
    F:=NullMat(nd,n);
    for a in LetterRepAssocWord(word) do
      i:=AbsInt(a);sgn:=SignInt(a);P:=PermutationMat(hg[i]^sgn,n);
      F:=F*P;
      if sgn=1 then F{[(i-1)*n+1..i*n]}:=F{[(i-1)*n+1..i*n]}+IdentityMat(n);
      else F{[(i-1)*n+1..i*n]}:=F{[(i-1)*n+1..i*n]}-P;fi;
    od;
    Add(coeffs,F);
  od;
  return rec(h:=h,hg:=hg,n:=n,r:=Length(hg),F:=coeffs);
end;;
T50CyclicCocycles:=function(pres,m,D)
local n,r,nd,Dlat,rows,j,block,v,row,F,Z,C,red,gencodes,codes,idx,x,y,
      zb,tg,gens,i,groups,g;
  n:=pres.n;r:=pres.r;nd:=n*r;
  Dlat:=Filtered(HermiteNormalFormIntegerMat(Concatenation(
    List(GeneratorsOfGroup(D),a->T50BaseVector(n,m,a)),m*IdentityMat(n))),
    v->ForAny(v,i->i<>0));
  rows:=List([1..nd],j->Concatenation(List(pres.F,F->F[j])));
  for block in [1..Length(pres.F)] do
    for v in Dlat do
      row:=List([1..n*Length(pres.F)],i->0);row{[(block-1)*n+1..block*n]}:=v;Add(rows,row);
    od;
  od;
  Z:=List(NullspaceIntMat(rows),v->v{[1..nd]});
  rows:=List([1..n],j->Concatenation(List(pres.hg,h->IdentityMat(n)[j]-PermutationMat(h,n)[j])));
  for block in [1..r] do
    for v in Dlat do
      row:=List([1..nd],i->0);row{[(block-1)*n+1..block*n]}:=v;Add(rows,row);
    od;
  od;
  C:=Filtered(HermiteNormalFormIntegerMat(rows),v->ForAny(v,i->i<>0));
  Assert(1,Length(C)=nd);
  red:=function(v)
  local cv,pos,c;
    for cv in C do
      pos:=PositionNonZero(cv);c:=(v[pos]-v[pos] mod cv[pos])/cv[pos];v:=v-c*cv;
    od;return Immutable(v);
  end;
  gencodes:=Set(List(Z,red));codes:=[Immutable(List([1..nd],i->0))];idx:=1;
  while idx<=Length(codes) do
    x:=codes[idx];
    for y in gencodes do v:=red(x+y);if not v in codes then Add(codes,v);fi;od;
    idx:=idx+1;
  od;
  zb:=T50Cycles(n,m);tg:=List(pres.hg,h->T50Lift(n,m,h));groups:=[];
  for x in codes do
    gens:=ShallowCopy(GeneratorsOfGroup(D));
    for i in [1..r] do Add(gens,tg[i]*Product([1..n],j->zb[j]^x[(i-1)*n+j]));od;
    g:=Group(gens);Assert(1,Size(g)=Size(D)*Size(pres.h));Add(groups,g);
  od;
  return groups;
end;;
T50UniformSections:=function(n,m,b,t,nt,kernels)
local h,pres,orbs,D,ns,raw,all,rows;
  h:=Group(List(GeneratorsOfGroup(t),a->T50Top(n,m,a)));pres:=T50CyclicPresentation(h,n);
  orbs:=OrbitsDomain(nt,kernels,OnPoints);all:=[];rows:=[];
  for D in List(orbs,o->o[1]) do
    ns:=Stabilizer(nt,D,OnPoints);raw:=T50CyclicCocycles(pres,m,D);
    raw:=T50FuseUniform(n,m,t,ns,D,raw);
    Append(all,raw);Add(rows,[Size(D),Length(raw)]);
  od;
  return rec(groups:=all,kernels:=Length(kernels),orbits:=Length(orbs),rows:=rows);
end;;
