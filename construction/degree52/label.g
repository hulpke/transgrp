# Identification of a group with a pair system among the constructed pair groups,
# without conjugacy search: normal form for the pair system, then the orbit of the
# kernel under N(H) and the class of the complement modulo the normalizer action
# (the codes of T50FuseCohomology).
T52CohOrbits:=function(b,t,nt,M,groups,p)
local pc,d,tg,r,f,w,proj,rows,i,j,A,v,vec,mv,C,code,codes,a,images,pa,orbs;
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
  Assert(0,Length(Set(codes))=Length(codes));
  pa:=[];
  for a in GeneratorsOfGroup(nt) do
    images:=List(groups,g->Position(codes,code(g^a)));
    Assert(0,not fail in images);Add(pa,PermList(images));
  od;
  orbs:=Orbits(Group(Concatenation([()],pa)),[1..Length(groups)]);
  return rec(codes:=codes,orbs:=orbs,code:=code);
end;;

T52Tops:=rec();;
T52GetTop:=function(m,hi,dir)
local key,d,h;
  key:=Concatenation(String(m),"_",String(hi));
  if IsBound(T52Tops.(key)) then return T52Tops.(key);fi;
  h:=TransitiveGroup(m,hi);
  d:=rec(h:=h,nh:=T52NormalizerSym(h,m),z:=T50Cycles(m,2));
  d.b:=Group(d.z);d.t:=Group(List(GeneratorsOfGroup(h),a->T50Lift(m,2,a)));
  d.reps:=List(OrbitsDomain(d.nh,MTX.BasesSubmodules(T50PermModule(h,m,2)),T50OnBasis),
    o->T50OnBasis(o[1],()));
  d.stored:=T50Load(Concatenation(dir,"/binary_n",String(m),"_h",String(hi),".g"));
  d.pres:=T52Presentation(h);d.mdata:=[];
  T52Tops.(key):=d;
  return d;
end;;

T52KernelBasis:=function(g,m)
local K,vecs;
  K:=Intersection(g,Group(T50Cycles(m,2)));
  vecs:=List(GeneratorsOfGroup(K),k->List([1..m],function(i)
    if (2*i-1)^k=2*i then return One(GF(2));fi;return Zero(GF(2));end));
  vecs:=Filtered(vecs,v->not IsZero(v));
  if Length(vecs)=0 then return [];fi;
  return T50OnBasis(BaseMat(vecs),());
end;;

# conjugate g (standard pairs, top exactly d.h) by an element of the lifted N(H)
# so that its kernel is one of the chosen representatives d.reps[k]; returns [k, g2]
T52NormalizeKernel:=function(d,g,m)
local v,k,a;
  v:=T52KernelBasis(g,m);
  k:=First([1..Length(d.reps)],i->Length(d.reps[i])=Length(v) and
    RepresentativeAction(d.nh,v,d.reps[i],T50OnBasis)<>fail);
  a:=RepresentativeAction(d.nh,v,d.reps[k],T50OnBasis);
  return [k,g^T50Lift(m,2,a)];
end;;

# label [hi, index in the stored list of top hi] of the pair (g, c), c a fixed-point-free
# involution centralizing g
T52Label:=function(g,c,dir)
local n,m,pairs,Hc,hi,d,tau,img,j,pi,g1,v,k,a,g2,md,raw,o,pos,s,cand,M,st,ns;
  n:=LargestMovedPoint(g);m:=n/2;
  pairs:=List(Cycles(c,[1..n]),Set);Assert(0,ForAll(pairs,x->Length(x)=2));
  Hc:=Action(g,pairs,OnSets);hi:=TransitiveIdentification(Hc);
  d:=T52GetTop(m,hi,dir);
  tau:=RepresentativeAction(SymmetricGroup(m),Hc,d.h);
  img:=[];
  for j in [1..m] do img[pairs[j][1]]:=2*(j^tau)-1;img[pairs[j][2]]:=2*(j^tau);od;
  pi:=PermList(img);g1:=g^pi;
  Assert(0,Action(g1,List([1..m],i->[2*i-1,2*i]),OnSets)=d.h);
  v:=T52NormalizeKernel(d,g1,m);k:=v[1];g2:=v[2];
  Assert(0,T52KernelBasis(g2,m)=d.reps[k]);
  if not IsBound(d.snorm) then
    # the stored groups, normalized the same way (their kernels are orbit
    # representatives of another run, not necessarily equal to d.reps)
    d.snorm:=List(d.stored,x->T52NormalizeKernel(d,x,m));
  fi;
  if not IsBound(d.mdata[k]) then
    M:=T50VectorGroup(d.reps[k],d.z);
    raw:=T52LinearComplements(m,d.pres,d.reps[k],d.z:basisonly);
    ns:=Stabilizer(d.nh,d.reps[k],T50OnBasis);
    st:=Group(Concatenation([()],List(GeneratorsOfGroup(ns),x->T50Lift(m,2,x))));
    o:=T52AffineCoh(d.b,d.t,st,M,raw);
    cand:=Filtered([1..Length(d.stored)],i->d.snorm[i][1]=k);
    o.cand:=List(cand,i->[i,Immutable(o.lam(d.snorm[i][2]))]);
    d.mdata[k]:=o;
  fi;
  o:=d.mdata[k];
  s:=T52AffineOrbit(o,o.lam(g2));
  return [hi,First(o.cand,x->x[2] in s)[1]];
  pos:=Position(o.codes,o.code(g2));
  if pos=fail then
    Print("DIAG top ",hi," k ",k," dim ",Length(d.reps[k])," in w ",IsSubgroup(ClosureGroup(d.b,d.t),g2),
      " kernel ok ",Intersection(g2,d.b)=T50VectorGroup(d.reps[k],d.z)," |codes| ",Length(o.codes),
      " recomputed ",Position(T52CohOrbits(d.b,d.t,Group(()),T50VectorGroup(d.reps[k],d.z),
        T52LinearComplements(m,d.pres,d.reps[k],d.z),2).codes,o.code(g2)),"\n");
  fi;
  s:=First(o.orbs,x->pos in x);
  return [hi,First(o.cand,x->x[2] in s)[1]];
end;;

# all labels of g: one for every fixed-point-free involution in the centralizer
T52AllLabels:=function(g,dir)
local c;
  c:=Centralizer(SymmetricGroup(LargestMovedPoint(g)),g);
  return Set(Filtered(c,x->Order(x)=2),x->T52Label(g,x,dir));
end;;

# Affine action of a normalizer on H^1. basis: the split complement and one
# complement for each basis vector of H^1 (all with kernel M). The code of a
# complement is linear in its cocycle; conjugation by a normalizing element
# maps codes affinely. Returns the coordinates map and one affine map per
# generator of nt, acting on row vectors in F_2^e.
T52AffineCoh:=function(b,t,nt,M,basis)
local o,Q,e,maps,a,img0,L,j,lam,mk;
  o:=T52CohOrbits(b,t,Group(()),M,basis,2);
  Q:=List(o.codes{[2..Length(basis)]},ShallowCopy);e:=Length(Q);
  Assert(0,IsZero(o.codes[1]) and (e=0 or RankMat(Q)=e));
  lam:=function(g)
    if e=0 then return [];fi;
    return SolutionMat(Q,o.code(g));
  end;
  maps:=[];
  for a in GeneratorsOfGroup(nt) do
    img0:=lam(basis[1]^a);
    L:=List([1..e],j->lam(basis[j+1]^a)-img0);
    Add(maps,[L,img0]);
  od;
  return rec(e:=e,lam:=lam,maps:=maps,code:=o.code,Q:=Q);
end;;
T52AffineOrbit:=function(A,x)
local orb,set,i,y,m;
  orb:=[Immutable(x)];set:=[Immutable(x)];i:=1;
  while i<=Length(orb) do
    for m in A.maps do
      if A.e=0 then y:=[];else y:=Immutable(orb[i]*m[1]+m[2]);fi;
      if not y in set then Add(orb,y);AddSet(set,y);fi;
    od;
    i:=i+1;
  od;
  return set;
end;;

# Representatives of the classes of complements (kernel M) up to conjugation
# by nt, from the affine action on H^1. basis as in T52AffineCoh.
T52AffineClasses:=function(b,t,nt,M,basis)
local A,e,vecs,idx,perms,m,orbs,pc,tg,r,d,mk,res,x,X,i;
  A:=T52AffineCoh(b,t,nt,M,basis);e:=A.e;
  if e=0 then return [basis[1]];fi;
  Assert(0,e<=22);
  vecs:=List(Tuples([0,1],e),x->Immutable(x*One(GF(2))));
  idx:=function(x) return 1+Sum([1..e],i->IntFFE(x[i])*2^(e-i));end;
  perms:=List(A.maps,m->PermList(List(vecs,x->idx(x*m[1]+m[2]))));
  orbs:=Orbits(Group(Concatenation([()],perms)),[1..Length(vecs)]);
  pc:=Pcgs(b);tg:=GeneratorsOfGroup(t);r:=Length(tg);d:=Length(pc);
  res:=[];
  for x in List(orbs,o->vecs[o[1]]) do
    X:=x*A.Q;
    Add(res,Group(Concatenation([()],GeneratorsOfGroup(M),
      List([1..r],i->tg[i]*PcElementByExponents(pc,List(X{[(i-1)*d+1..i*d]},IntFFE))))));
  od;
  return res;
end;;
