LoadPackage("transgrp");;
LoadPackage("primgrp");;
SetAssertionLevel(1);;
T50Dump:=function(path,groups,n)
  PrintTo(path,"return ",List(groups,g->List(GeneratorsOfGroup(g),a->ListPerm(a,n))),";\n");
end;;
T50Load:=path->List(ReadAsFunction(path)(),gs->Group(List(gs,PermList)));;
T50Lift:=function(n,m,a)
  return PermList(List([0..n*m-1],i->m*((QuoInt(i,m)+1)^a-1)+i mod m+1));
end;;
T50Cycles:=function(n,m)
  return List([0..n-1],i->PermList(List([0..n*m-1],function(j)
    if QuoInt(j,m)=i then return m*i+(j mod m+1) mod m+1; fi;
    return j+1;
  end)));
end;;
T50Unique:=function(ambient,groups)
local reps,g,h,dup,keys,key,dom,i;
  reps:=[];keys:=[];
  if IsPermGroup(ambient) then dom:=MovedPoints(ambient);else dom:=fail;fi;
  for g in groups do
    key:=[Size(g)];
    if dom<>fail then Add(key,SortedList(List(Orbits(g,dom),Length)));fi;
    dup:=false;
    for i in [1..Length(reps)] do
      if key=keys[i] and IsConjugate(ambient,g,reps[i]) then dup:=true;break;fi;
    od;
    if not dup then Add(reps,g);Add(keys,key);fi;
  od;
  return reps;
end;;
T50Normalizer:=function(w,k)
local iso,f,nf,ep;
  if IsSolvableGroup(w) and IsPermGroup(w) then
    iso:=IsomorphismPcGroup(w);return PreImage(iso,Normalizer(Image(iso),Image(iso,k)));
  fi;
  f:=FittingSubgroup(k);
  if Size(f)>1 and f<>k then
    if IsNormal(w,f) then nf:=w;else nf:=Normalizer(w,f);fi;
    ep:=NaturalHomomorphismByNormalSubgroup(nf,f);
    return PreImage(ep,Normalizer(Image(ep),Image(ep,k)));
  fi;
  return Normalizer(w,k);
end;;
T50PermModule:=function(h,n,q)
  return GModuleByMats(List(GeneratorsOfGroup(h),a->PermutationMat(a,n,GF(q))),GF(q));
end;;
T50VectorGroup:=function(vectors,z)
local gens,v,j,a;
  gens:=[];
  for v in vectors do
    a:=(); for j in [1..Length(v)] do a:=a*z[j]^Int(v[j]); od;
    Add(gens,a);
  od;
  return Group(Concatenation([()],gens));
end;;
T50Binary:=function(n,hi,outdir)
local h,nh,z,b,w,nw,kernels,k,ep,q,a,cs,c,raw,reps,start,details;
  start:=Runtime(); h:=TransitiveGroup(n,hi); nh:=Normalizer(SymmetricGroup(n),h);
  z:=T50Cycles(n,2); b:=Group(z);
  w:=Group(Concatenation(z,List(GeneratorsOfGroup(h),a->T50Lift(n,2,a))));
  nw:=Group(Concatenation(z,List(GeneratorsOfGroup(nh),a->T50Lift(n,2,a))));
  kernels:=List(MTX.BasesSubmodules(T50PermModule(h,n,2)),v->T50VectorGroup(v,z));
  raw:=[]; details:=[];
  for k in kernels do
    Assert(1,IsNormal(w,k));
    ep:=NaturalHomomorphismByNormalSubgroup(w,k); q:=Image(ep); a:=Image(ep,b);
    cs:=ComplementClassesRepresentatives(q,a);
    Add(details,[Size(k),Length(cs)]);
    for c in cs do
      c:=PreImage(ep,c);
      Assert(1,Size(c)=Size(k)*Size(h) and Intersection(c,b)=k);
      if IsTransitive(c,[1..2*n]) then Add(raw,c); fi;
    od;
  od;
  reps:=T50Unique(nw,raw);
  T50Dump(Concatenation(outdir,"/binary_n",String(n),"_h",String(hi),".g"),reps,2*n);
  PrintTo(Concatenation(outdir,"/binary_stats_n",String(n),"_h",String(hi),".g"),
    "return ",[n,hi,Length(kernels),Length(raw),Length(reps),Runtime()-start,details],";\n");
  Print("binary n=",n," H=",hi," kernels=",Length(kernels)," raw=",Length(raw),
    " pairs=",Length(reps)," ms=",Runtime()-start,"\n");
  return reps;
end;;
T50FullNormalizer:=function(g,n)
local k,ng,ep;
  k:=FittingSubgroup(g);
  if Size(k)=1 then k:=Socle(g);fi;
  if k=g then return Normalizer(SymmetricGroup(n),g);fi;
  ng:=Normalizer(SymmetricGroup(n),k);
  ep:=NaturalHomomorphismByNormalSubgroup(ng,k);
  return PreImage(ep,Normalizer(Image(ep),Image(ep,g)));
end;;
