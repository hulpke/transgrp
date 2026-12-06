# Requires common.g. All complements are fused in the appropriate normalizer.
T50OnBasis:=function(v,a)
local u;
  if Length(v)=0 then return []; fi;
  u:=List(v,row->Permuted(row,a)); TriangulizeMat(u);
  return ImmutableMatrix(DefaultFieldOfMatrix(v),u);
end;;
T50BinaryFast:=function(n,hi,outdir)
local h,nh,z,b,w,t,bs,orbs,v,k,ns,ep,a,u,cs,raw,start,details,all,
  hp,qt,aq,small,j,st,qn,modN,orbN;
  start:=Runtime();h:=TransitiveGroup(n,hi);nh:=T50FullNormalizer(h,n);
  z:=T50Cycles(n,2);b:=Group(z);t:=Group(List(GeneratorsOfGroup(h),a->T50Lift(n,2,a)));
  w:=ClosureGroup(b,t);hp:=PCore(h,Last(PrimeDivisors(n)));
  if Size(hp)=1 then
    hp:=Socle(h);modN:=T50PermModule(hp,n,2);orbN:=Orbits(hp,[1..n]);
    # Complete reducibility and Shapiro imply H^1(hp,V/M)=0 for every M;
    # otherwise no reduction.
    if not (Length(MTX.BasisSocle(modN))=n and
        ForAll(orbN,o->ForAll(AbelianInvariants(Stabilizer(hp,o[1])),a->a mod 2=1))) then
      hp:=TrivialSubgroup(h);
    fi;
    Print("  socle reduction: ",Size(hp)>1,"\n");
  fi;
  if Size(hp)>1 then
    qt:=Group(List(GeneratorsOfGroup(hp),a->T50Lift(n,2,a)));
    aq:=Group(List(Orbits(hp,[1..n]),o->Product(z{o})));small:=ClosureGroup(aq,t);
  fi;
  bs:=MTX.BasesSubmodules(T50PermModule(h,n,2));
  orbs:=OrbitsDomain(nh,bs,T50OnBasis);all:=[];details:=[];
  for v in List(orbs,o->o[1]) do
    k:=T50VectorGroup(v,z);ns:=Stabilizer(nh,v,T50OnBasis);
    if k=b then raw:=[w];cs:=[w];
    elif Size(hp)>1 then
      # Vanishing H^1 on the chosen normal subgroup gives the canonical top lift.
      j:=ClosureGroup(Intersection(k,aq),qt);
      Assert(1,IsNormal(small,j));
      ep:=NaturalHomomorphismByNormalSubgroup(small,j);u:=Image(ep);a:=Image(ep,aq);
      cs:=ComplementClassesRepresentatives(u,a);
      raw:=List(cs,c->ClosureGroup(k,PreImage(ep,c)));
    else
      ep:=NaturalHomomorphismByNormalSubgroup(w,k);u:=Image(ep);a:=Image(ep,b);
      cs:=ComplementClassesRepresentatives(u,a);raw:=List(cs,c->PreImage(ep,c));
    fi;
    raw:=Filtered(raw,g->IsTransitive(g,[1..2*n]));
    for u in raw do Assert(1,Size(u)=Size(k)*Size(h) and Intersection(u,b)=k);od;
    st:=Group(List(GeneratorsOfGroup(ns),a->T50Lift(n,2,a)));
    raw:=T50FuseCohomology(b,t,st,k,raw,2);
    Append(all,raw);Add(details,[Length(v),Length(cs),Length(raw)]);
    Print("  submodule dim ",Length(v)," complements ",Length(cs)," classes ",Length(raw)," ms=",Runtime()-start,"\n");
  od;
  T50Dump(Concatenation(outdir,"/binary_n",String(n),"_h",String(hi),".g"),all,2*n);
  PrintTo(Concatenation(outdir,"/binary_stats_n",String(n),"_h",String(hi),".g"),
    "return ",[n,hi,Length(bs),Length(orbs),Length(all),Runtime()-start,details],";\n");
  Print("binary-fast n=",n," H=",hi," submodules=",Length(bs)," orbits=",Length(orbs),
    " classes=",Length(all)," ms=",Runtime()-start,"\n");
  return all;
end;;
T50AbelianKernels:=function(b,t,p)
local pc,mats,module,bs;
  pc:=Pcgs(b);
  mats:=List(GeneratorsOfGroup(t),g->List(pc,
    z->List(ExponentsOfPcElement(pc,z^g),i->i*One(GF(p)))));
  module:=GModuleByMats(mats,GF(p));
  bs:=MTX.BasesSubmodules(module);
  return List(bs,v->T50VectorGroup(v,pc));
end;;
T50Sections:=function(b,t,nt,kernels)
local w,orb,ans,k,ns,nk,ep,q,a,u,cs,c,rows,raw,prime;
  w:=ClosureGroup(b,t); orb:=OrbitsDomain(nt,kernels,OnPoints);ans:=[];rows:=[];
  for k in List(orb,o->o[1]) do
    ns:=Stabilizer(nt,k,OnPoints);nk:=ClosureGroup(b,ns);
    Assert(1,IsSubgroup(nk,w) and IsNormal(nk,k));
    ep:=NaturalHomomorphismByNormalSubgroup(nk,k);q:=Image(ep);
    a:=Image(ep,b);u:=Image(ep,w);
    cs:=ComplementClassesRepresentatives(u,a);raw:=List(cs,c->PreImage(ep,c));
    if IsElementaryAbelian(b) then
      prime:=PrimeDivisors(Size(b))[1];
      raw:=T50FuseCohomology(b,t,ns,k,raw,prime);
    elif Exponent(b)=4 then
      raw:=T50FuseUniform(LogInt(Size(b),4),4,t,ns,k,raw);
    else Error("Unsupported abelian base");fi;
    for c in raw do
      Assert(1,Intersection(c,b)=k and Size(c)=Size(k)*Size(t));Add(ans,c);
    od;
    Add(rows,[Size(k),Length(raw)]);
  od;
  return rec(groups:=ans,kernels:=Length(kernels),orbits:=Length(orb),rows:=rows);
end;;
