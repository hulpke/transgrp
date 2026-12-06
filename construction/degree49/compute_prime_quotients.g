LoadPackage("transgrp");;
CyclicCodeKernels:=function(p,q,w,z,t)
local f,x,factors,ans,ss,poly,coeff,v,j,gens,m;
  f:=GF(q);; x:=Indeterminate(f);;
  factors:=Factors(x^p-One(f));; ans:=[];;
  for ss in Combinations([1..Length(factors)]) do
    poly:=One(x);;
    for j in ss do poly:=poly*factors[j]; od;
    v:=One(w);;
    if DegreeOfLaurentPolynomial(poly)<p then
      coeff:=CoefficientsOfUnivariatePolynomial(poly);;
      for j in [1..Length(coeff)] do v:=v*z[j]^Int(coeff[j]); od;
    fi;
    gens:=[];; for j in [0..p-1] do Add(gens,v^(t^j)); od;
    m:=Group(gens);;
    if IsNormal(w,m) then Add(ans,m); fi;
  od;
  return ans;
end;;
RunPrimeQuotients:=function()
local q,total,hi,h,nh,lift,basegens,w,nw,b,ts,t,orb,z,kernels,raw,details,m,ep,qw,a,cs,cc,reps,g,duplicate,r,out;
for q in [2,3] do
  total:=0;;
  for hi in [1..7] do
    h:=TransitiveGroup(7,hi);; nh:=Normalizer(SymmetricGroup(7),h);;
    lift:=a->PermList(List([0..7*q-1],i->q*((QuoInt(i,q)+1)^a-1)+i mod q+1));;
    basegens:=List([0..6],i->PermList(List([0..7*q-1],function(j)
      if QuoInt(j,q)=i then return q*i+(j mod q+1) mod q+1; fi;
      return j+1;
    end)));;
    w:=Group(Concatenation(basegens,List(GeneratorsOfGroup(h),lift)));;
    nw:=Group(Concatenation(basegens,List(GeneratorsOfGroup(nh),lift)));;
    b:=Group(basegens);;
    ts:=GeneratorsOfGroup(SylowSubgroup(h,7))[1];; t:=lift(ts);;
    orb:=List([0..6],i->1^(ts^i));; z:=List(orb,i->basegens[i]);;
    kernels:=CyclicCodeKernels(7,q,w,z,t);; raw:=[];; details:=[];;
    for m in kernels do
      ep:=NaturalHomomorphismByNormalSubgroup(w,m);; qw:=Image(ep);;
      a:=Image(ep,b);;
      cs:=ComplementClassesRepresentatives(qw,a);;
      Add(details,[LogInt(Size(m),q),Length(cs)]);;
      for cc in cs do Add(raw,PreImage(ep,cc)); od;
    od;
    reps:=[];;
    for g in raw do
      duplicate:=false;;
      for r in reps do
        if Size(r)=Size(g) and IsConjugate(nw,g,r) then duplicate:=true;; break; fi;
      od;
      if not duplicate then Add(reps,g); fi;
    od;
    total:=total+Length(reps);;
    Print("quotient q ",q," top ",hi," kernels ",Length(kernels),
      " raw ",Length(raw)," classes ",Length(reps)," details ",details,"\n");
    out:=List(reps,g->List(GeneratorsOfGroup(g),a->ListPerm(a,7*q)));;
    PrintTo(Concatenation("data/quotient_q",String(q),"_h",String(hi),".g"),"return ",out,";\n");
  od;
  Print("quotient q ",q," total ",total,"\n");
od;
end;;
RunPrimeQuotients();;
QUIT;
