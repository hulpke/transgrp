# Properties in the format of TRANSPROPERTIES (TransGrp) and a test for
# minimal transitivity, for every group in the files of one job.
LoadPackage("transgrp");;
Reset(GlobalMersenneTwister,1);; Reset(GlobalRandomSource,1);;
ConvProps:=function(g,n)
local dom,p;
  dom:=[1..n];
  p:=[Size(g),0,Transitivity(g,dom),SignPermGroup(g),"false",
    CntOp(g,OrbitsDomain(g,TransCombinat(dom,2),OnSets),OnSets),
    CntOp(g,OrbitsDomain(g,TransArrange(dom,2),OnTuples),OnTuples),
    CntOp(g,OrbitsDomain(g,TransCombinat(dom,3),OnSets),OnSets)];
  if IsPrimitive(g,dom) then p[2]:=1;fi;
  return p;
end;;
# true, false, or "open" (left for a separate decision).
# A subgroup containing a Sylow p-subgroup of g for every prime p dividing n
# is transitive: each of its orbit lengths is divisible by n.
ConvMinimal:=function(g,n)
local dom,h,j,p,pi,phi,ep,q;
  dom:=[1..n];pi:=Set(Factors(n));
  h:=Group(Concatenation([()],Concatenation(List(pi,p->GeneratorsOfGroup(SylowSubgroup(g,p))))));
  if Size(h)<Size(g) then Assert(0,IsTransitive(h,dom));return false;fi;
  h:=DerivedSubgroup(g);
  if Size(h)<Size(g) and IsTransitive(h,dom) then return false;fi;
  for j in [1..200] do
    h:=Group(PseudoRandom(g),PseudoRandom(g));
    if IsTransitive(h,dom) and Size(h)<Size(g) then return false;fi;
  od;
  for p in Set(Factors(Size(g))) do
    h:=Normalizer(g,SylowSubgroup(g,p));
    if Size(h)<Size(g) and IsTransitive(h,dom) then return false;fi;
  od;
  if IsPGroup(g) then
    # maximal subgroups are the preimages of the hyperplanes of g/Phi(g)
    phi:=FrattiniSubgroup(g);ep:=NaturalHomomorphismByNormalSubgroup(g,phi);
    q:=Image(ep);
    return ForAll(MaximalSubgroups(q),m->not IsTransitive(PreImage(ep,m),dom));
  fi;
  if Size(g)>10^8 then return "open";fi;
  return ForAll(MaximalSubgroupClassReps(g),h->not IsTransitive(h,dom));
end;;
ConvJob:=function(n,files,outname)
local out,f,first,lst,i,g,t,pr,mi;
  out:=OutputTextFile(outname,false);SetPrintFormattingStatus(out,false);
  AppendTo(out,"return [\n");
  for f in files do
    first:=Int(f[2]);lst:=ReadAsFunction(f[1])();
    for i in [1..Length(lst)] do
      g:=Group(List(lst[i],PermList));
      t:=Runtime();pr:=ConvProps(g,n);t:=Runtime()-t;
      if t>20000 then Print("  slow properties ",n," ",first+i-1," ms=",t,"\n");fi;
      t:=Runtime();mi:=ConvMinimal(g,n);t:=Runtime()-t;
      if t>20000 then Print("  slow minimality ",n," ",first+i-1," ms=",t,"\n");fi;
      Print("  group ",n," ",first+i-1," size ",pr[1],"\n");
      AppendTo(out,[first+i-1,pr,mi,List(SmallGeneratingSet(g),a->ListPerm(a,n))],",\n");
    od;
    Print(f[1]," done ms=",Runtime()-t,"\n");
  od;
  AppendTo(out,"];\n");CloseStream(out);
  Print("JOB DONE\n");
end;;
