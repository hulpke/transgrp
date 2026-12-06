# Complete invariant for conjugacy by an elementary abelian base.
T50FuseCohomology:=function(b,t,nt,M,groups,p)
local pc,d,tg,r,f,w,proj,rows,i,j,A,v,vec,mv,C,code,codes,a,images,pa,orbs;
  if Length(groups)<=1 then return groups;fi;
  pc:=Pcgs(b);d:=Length(pc);tg:=GeneratorsOfGroup(t);r:=Length(tg);f:=GF(p);
  w:=ClosureGroup(b,t);
  proj:=GroupHomomorphismByImagesNC(w,t,
    Concatenation(GeneratorsOfGroup(b),tg),
    Concatenation(List(GeneratorsOfGroup(b),a->One(t)),tg));
  SetKernelOfMultiplicativeGeneralMapping(proj,b);SetIsSurjective(proj,true);
  A:=List(tg,a->List(pc,z->List(ExponentsOfPcElement(pc,z^a),i->i*One(f))));
  rows:=[];
  for j in [1..d] do
    Add(rows,Concatenation(List([1..r],i->IdentityMat(d,f)[j]-A[i][j])));
  od;
  mv:=List(GeneratorsOfGroup(M),a->List(ExponentsOfPcElement(pc,a),i->i*One(f)));
  for i in [1..r] do
    for v in mv do
      vec:=List([1..d*r],j->Zero(f));vec{[(i-1)*d+1..i*d]}:=v;Add(rows,vec);
    od;
  od;
  C:=BaseMat(rows);
  code:=function(g)
  local gp,vec,cv,pos,h,gg;
    gp:=GroupHomomorphismByImagesNC(g,t,GeneratorsOfGroup(g),
      List(GeneratorsOfGroup(g),a->Image(proj,a)));
    SetKernelOfMultiplicativeGeneralMapping(gp,M);SetIsSurjective(gp,true);
    vec:=[];
    for h in tg do
      gg:=PreImagesRepresentative(gp,h);
      Append(vec,List(ExponentsOfPcElement(pc,h^-1*gg),i->i*One(f)));
    od;
    for cv in C do
      pos:=PositionNonZero(cv);vec:=vec-(vec[pos]/cv[pos])*cv;
    od;
    return Immutable(vec);
  end;
  codes:=List(groups,code);
  Assert(1,Length(Set(codes))=Length(codes));
  pa:=[];
  for a in GeneratorsOfGroup(nt) do
    images:=List(groups,g->Position(codes,code(g^a)));
    Assert(1,not fail in images);Add(pa,PermList(images));
  od;
  orbs:=Orbits(Group(Concatenation([()],pa)),[1..Length(groups)]);
  return List(orbs,o->groups[o[1]]);
end;;
