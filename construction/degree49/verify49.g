T49Load:=function(path)
  return List(ReadAsFunction(path)(),gs->Group(List(gs,PermList)));
end;;

T49PrimePart:=function(n,p)
local a;
  a:=1; while n mod p=0 do n:=n/p; a:=a*p; od; return a;
end;;

T49CompressAffine:=function(g,p,m)
local units,images,i,u0,u1,target,e,lambda,j,k,gens,a;
  units:=List([0..p-2],i->Int(Z(p))^i mod p); gens:=[];
  for a in GeneratorsOfGroup(g) do
    images:=[];
    for i in [0..p-1] do
      u0:=(p*i+1)^a-1; u1:=(p*i+2)^a-1;
      target:=QuoInt(u0,p); lambda:=(u1-u0) mod p;
      e:=Position(units,lambda)-1;
      for j in [0..p-1] do
        Assert(1,(p*i+j+1)^a-1=p*target+((u0 mod p)+lambda*j) mod p);
      od;
      for k in [0..m-1] do Add(images,m*target+(k+e) mod m+1); od;
    od;
    Add(gens,PermList(images));
  od;
  return Group(gens);
end;;

T49CompressSign:=function(g,p)
local gens,a,images,i,loc,target,e,k;
  gens:=[];
  for a in GeneratorsOfGroup(g) do
    images:=[];
    for i in [0..p-1] do
      target:=QuoInt((p*i+1)^a-1,p);
      loc:=PermList(List([1..p],j->((p*i+j)^a-1) mod p+1));
      e:=(1-SignPerm(loc))/2;
      for k in [0,1] do Add(images,2*target+(k+e) mod 2+1); od;
    od;
    Add(gens,PermList(images));
  od;
  return Group(gens);
end;;

T49CompressScalarProduct:=function(g,p)
local r,gens,a,u,i,target,e,images,scalar;
  r:=T49CompressAffine(g,p,p-1); gens:=[];
  for a in GeneratorsOfGroup(r) do
    scalar:=(1^a-1) mod (p-1);
    images:=List([0..p-2],i->(i+scalar) mod (p-1)+1);
    for i in [0..p-1] do
      u:=((p-1)*i+1)^a-1;
      Assert(1,u mod (p-1)=scalar);
      Add(images,(p-1)+QuoInt(u,p-1)+1);
    od;
    Add(gens,PermList(images));
  od;
  return Group(gens);
end;;

T49CompareQuotient:=function(groups,p,m,hi,path)
local h,nh,z,nw,known,hits,g,j,matches;
  h:=TransitiveGroup(p,hi); nh:=Normalizer(SymmetricGroup(p),h);
  z:=T49BaseCycles(p,m);
  nw:=Group(Concatenation(z,List(GeneratorsOfGroup(nh),a->T49BlockLift(p,m,a))));
  known:=T49Load(path); hits:=[];
  for g in groups do
    matches:=[];
    for j in [1..Length(known)] do
      if Size(g)=Size(known[j]) and IsConjugate(nw,g,known[j]) then Add(matches,j); fi;
    od;
    Assert(1,Length(matches)=1); Add(hits,matches[1]);
  od;
  Assert(1,Length(hits)=Length(known) and Set(hits)=[1..Length(known)]);
  return Length(hits);
end;;

T49Verify:=function(prim,normal,grid,exc,full,outdir)
local p,n,blocks,g,P,keys,parts,key,i,j,ng,ep,q,images,distinct,
  scalar,h,nh,c,compressed,bysign,byaff,bysimple,act,k,top,hi,localorder,
  ngroups,unique,all,rows,records,idx,tag,filename;
  p:=7; n:=49; blocks:=List([0..6],i->[7*i+1..7*i+7]);
  all:=Concatenation(prim,normal,grid,exc,full);
  for g in prim do Assert(1,IsPrimitive(g)); od;
  for g in Concatenation(normal,exc,full) do
    Assert(1,Length(AllBlocks(g))=1);
  od;
  for g in grid do Assert(1,Length(AllBlocks(g))>=2); od;
  Print("VERIFY block partitions all groups passed\n");

  keys:=[]; parts:=[];
  for g in normal do
    P:=PCore(g,7); Assert(1,Size(P)=T49PrimePart(Size(g),7));
    key:=[Size(P),Exponent(P)]; i:=Position(keys,key);
    if i=fail then Add(keys,key); Add(parts,[]); i:=Length(keys); fi;
    Add(parts[i],g);
  od;
  for i in [1..Length(keys)] do
    P:=PCore(parts[i][1],7);
    for g in parts[i] do Assert(1,PCore(g,7)=P); od;
    ng:=Normalizer(SymmetricGroup(n),P); ep:=NaturalHomomorphismByNormalSubgroup(ng,P);
    q:=Image(ep); images:=List(parts[i],g->Image(ep,g));
    distinct:=T49Unique(q,images); Assert(1,Length(distinct)=Length(parts[i]));
  od;
  Assert(1,Length(keys)=10 and Sum(parts,Length)=144);
  Print("VERIFY normal Sylow conjugacy in ten normalizer quotients passed\n");

  unique:=T49Unique(SymmetricGroup(n),grid); Assert(1,Length(unique)=42);
  for g in grid do
    P:=SylowSubgroup(g,7); Assert(1,Size(P)=49 and IsElementaryAbelian(P));
  od;
  Print("VERIFY 42 array groups pairwise nonconjugate in S49 passed\n");

  scalar:=Group(PermList([2,3,4,5,6,1]));
  ng:=DirectProduct(scalar,SymmetricGroup(p));
  compressed:=List(exc,g->T49CompressScalarProduct(g,p));
  Assert(1,Length(T49Unique(ng,compressed))=44);
  for g in exc do
    P:=SylowSubgroup(g,7); Assert(1,Size(P)=7^7 and Exponent(P)=7);
  od;
  Print("VERIFY 44 exceptional groups through scalar product quotient passed\n");

  byaff:=List([1..7],i->[]); bysign:=List([1..7],i->[]); bysimple:=List([1..7],i->[]);
  for g in full do
    Assert(1,T49PrimePart(Size(g),7)=7^8);
    act:=ActionHomomorphism(g,blocks,OnSets); k:=Kernel(act); top:=Image(act);
    hi:=Position([7,14,21,42,168,2520,5040],Size(top));
    Assert(1,hi<>fail and IsConjugate(SymmetricGroup(7),top,TransitiveGroup(7,hi)));
    localorder:=Size(Action(k,[1..7]));
    if localorder in [7,14,21,42] then
      Add(byaff[hi],T49CompressAffine(g,7,6));
    elif localorder in [2520,5040] then
      Add(bysign[hi],T49CompressSign(g,7));
    elif localorder=168 then Add(bysimple[hi],g);
    else Error("unexpected full local kernel"); fi;
  od;
  rows:=[];
  for hi in [1..7] do
    # Quotient files use the fixed top group on the labelled seven blocks.
    # Every group constructed here preserves that same labelling.
    i:=T49CompareQuotient(byaff[hi],7,6,hi,
      Concatenation(outdir,"/quotient_p7_m6_h",String(hi),".g"));
    j:=T49CompareQuotient(bysign[hi],7,2,hi,
      Concatenation(outdir,"/quotient_q2_h",String(hi),".g"));
    Assert(1,Length(bysimple[hi])=1); Add(rows,[hi,i,j,1]);
  od;
  Assert(1,Sum(byaff,Length)=224 and Sum(bysign,Length)=44 and Sum(bysimple,Length)=7);
  Print("VERIFY full Sylow quotient bijections passed ",rows,"\n");

  records:=[]; idx:=0;
  for tag in ["primitive","normal_sylow","array","exceptional","full_sylow"] do
    if tag="primitive" then parts:=prim;
    elif tag="normal_sylow" then parts:=normal;
    elif tag="array" then parts:=grid;
    elif tag="exceptional" then parts:=exc;
    else parts:=full; fi;
    for g in parts do
      idx:=idx+1; Add(records,[idx,tag,Size(g),T49PrimePart(Size(g),7),Length(AllBlocks(g))]);
    od;
  od;
  PrintTo(Concatenation(outdir,"/verification_degree49.g"),"return ",records,";\n");
  Print("VERIFIED CENSUS degree=49 total=",Length(all),
    " counts=",List([prim,normal,grid,exc,full],Length),"\n");
  return true;
end;;
