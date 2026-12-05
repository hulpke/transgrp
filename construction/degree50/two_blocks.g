Read("output/transitive50/common.g");;
Read("output/transitive50/selfdual.g");;
T50TwoBlocks:=function(n,hi,outdir)
local s,l,d,sw,w,kernels,raw,k,nk,ep,q,classes,cl,c,g,reps,start,details,top,pk,nl,q0,subs;
  start:=Runtime(); s:=SymmetricGroup(n); l:=Subgroup(s,GeneratorsOfGroup(TransitiveGroup(n,hi)));
  nl:=T50FullNormalizer(l,n); l:=Subgroup(nl,GeneratorsOfGroup(l)); d:=DirectProduct(nl,nl);
  sw:=PermList(Concatenation([n+1..2*n],[1..n])); w:=ClosureGroup(d,sw);
  kernels:=T50SelfDualKernels(l,nl,n);
  Print("two-block n=",n," L=",hi," raw kernels=",Length(kernels),"\n");
  raw:=[]; details:=[];
  for k in kernels do
    Assert(1,Set(Orbits(k,[1..2*n]),Set)=[[1..n],[n+1..2*n]]);
    nk:=T50Normalizer(w,k);
    if not IsSubgroup(d,nk) then
      ep:=NaturalHomomorphismByNormalSubgroup(nk,k); q:=Image(ep);
      q0:=Image(ep,Intersection(nk,d));
      if IsSolvableGroup(q0) then subs:=ComplementClassesRepresentatives(q,q0);
      else subs:=List(Filtered(ConjugacyClasses(q),c->Order(Representative(c))=2),
        c->Group(Representative(c)));fi;
      for c in subs do
        g:=PreImage(ep,c);
        if IsTransitive(g,[1..2*n]) then
          Assert(1,Intersection(g,d)=k and Size(g)=2*Size(k));
          Add(raw,g);
        fi;
      od;
      Add(details,[Size(k),Size(q),Length(subs)]);
    else Add(details,[Size(k),0,0]); fi;
  od;
  # SubdirectProducts gives base-conjugacy classes. Every kernel admitting a
  # swap is already conjugate to its swap in the base; such kernels need no further fusion.
  reps:=raw;
  T50Dump(Concatenation(outdir,"/two_blocks_n",String(n),"_l",String(hi),".g"),reps,2*n);
  PrintTo(Concatenation(outdir,"/two_stats_n",String(n),"_l",String(hi),".g"),
    "return ",[n,hi,Length(kernels),Length(reps),Runtime()-start,details],";\n");
  Print("two-block n=",n," L=",hi," kernels=",Length(kernels)," pairs=",Length(reps)," ms=",Runtime()-start,"\n");
  return reps;
end;;
