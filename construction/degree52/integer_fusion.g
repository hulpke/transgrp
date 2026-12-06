# Conjugacy over a uniform cyclic base C_m^n, using the integer coboundary lattice.
T50FuseUniform:=function(n,m,t,nt,D,groups)
local tg,hg,r,rows,j,u,vec,row,mv,i,C,blocks,code,codes,images,pa,a,orbs;
  if Length(groups)<=1 then return groups;fi;
  tg:=GeneratorsOfGroup(t);hg:=List(tg,a->T50Top(n,m,a));r:=Length(tg);
  rows:=[];
  for j in [1..n] do
    row:=[];
    for u in hg do
      vec:=List([1..n],i->0);vec[j]:=1;vec[j^u]:=vec[j^u]-1;Append(row,vec);
    od;
    Add(rows,row);
  od;
  mv:=List(GeneratorsOfGroup(D),a->T50BaseVector(n,m,a));
  for i in [1..r] do
    for vec in mv do
      row:=List([1..n*r],j->0);row{[(i-1)*n+1..i*n]}:=vec;Add(rows,row);
    od;
  od;
  Append(rows,m*IdentityMat(n*r));
  C:=Filtered(HermiteNormalFormIntegerMat(rows),v->ForAny(v,i->i<>0));
  Assert(1,Length(C)=n*r);blocks:=List([0..n-1],i->[m*i+1..m*i+m]);
  code:=function(g)
  local gp,v,cv,pos,coeff,i;
    gp:=ActionHomomorphism(g,blocks,OnSets);SetKernelOfMultiplicativeGeneralMapping(gp,D);
    v:=Concatenation(List([1..r],i->T50BaseVector(n,m,tg[i]^-1*PreImagesRepresentative(gp,hg[i]))));
    for cv in C do
      pos:=PositionNonZero(cv);Assert(1,cv[pos]>0);
      coeff:=(v[pos]-v[pos] mod cv[pos])/cv[pos];v:=v-coeff*cv;
    od;
    return Immutable(v);
  end;
  codes:=List(groups,code);Assert(1,Length(Set(codes))=Length(codes));pa:=[];
  for a in GeneratorsOfGroup(nt) do
    images:=List(groups,g->Position(codes,code(g^a)));
    Assert(1,not fail in images);Add(pa,PermList(images));
  od;
  orbs:=Orbits(Group(Concatenation([()],pa)),[1..Length(groups)]);
  return List(orbs,o->groups[o[1]]);
end;;
