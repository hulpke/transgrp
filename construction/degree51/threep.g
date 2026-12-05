#############################################################################
##
##  threep.g       Transitive groups of degree 3p for a prime p > 3
##
##  An imprimitive group of degree 3p has blocks of size p (three blocks) or
##  of size 3 (p blocks). The points are numbered blockwise: with blocks of
##  size m the i-th block is [m*(i-1)+1..m*i].
##
LoadPackage("transgrp");;
LoadPackage("primgrp");;
SetAssertionLevel(1);;

# The element with base part a_i in Sym(m) on block i and top part h.
T3PElement:=function(n,m,a,h)
  return PermList(Concatenation(List([1..n],
    i->List([1..m],j->m*(i^h-1)+j^a[i^h]))));
end;;
T3PTop:=function(n,m,g)
  return PermList(List([1..n],i->QuoInt((m*(i-1)+1)^g-1,m)+1));
end;;

#############################################################################
##
##  Blocks of size p, three blocks
##
# Subgroups of C_c wr H (diag=false) or C_c x H (diag=true) which project
# onto H, up to conjugacy under C_c wr S_3 or C_c x S_3. Returns a list of
# generator lists, each generator as [exponent vector, top permutation].
T3PQuotients:=function(c,H,diag)
local s3,one,cyc,b,w,nw,t,nt,kernels,raw,k,ep,r,reps,dec;
  s3:=SymmetricGroup(3);one:=[(),(),()];
  if c=1 then return [List(GeneratorsOfGroup(H),h->[[0,0,0],h])];fi;
  cyc:=PermList(Concatenation([2..c],[1]));
  if diag then b:=Group(T3PElement(3,c,[cyc,cyc,cyc],()));
  else b:=Group(List([1..3],i->T3PElement(3,c,List([1..3],function(j)
         if i=j then return cyc;fi;return ();end),())));fi;
  t:=List(GeneratorsOfGroup(H),h->T3PElement(3,c,one,h));
  nt:=List(GeneratorsOfGroup(s3),h->T3PElement(3,c,one,h));
  w:=ClosureGroup(b,t);nw:=ClosureGroup(b,nt);
  kernels:=Filtered(NormalSubgroups(w),k->IsSubgroup(b,k));
  raw:=[];
  for k in kernels do
    if k=b then Add(raw,w);else
      ep:=NaturalHomomorphismByNormalSubgroup(w,k);
      for r in ComplementClassesRepresentatives(Image(ep),Image(ep,b)) do
        Add(raw,PreImage(ep,r));
      od;
    fi;
  od;
  reps:=[];
  for r in raw do
    Assert(1,Size(r)=Size(H)*Size(Intersection(r,b)));
    if ForAll(reps,x->Size(x)<>Size(r) or not IsConjugate(nw,x,r)) then
      Add(reps,r);
    fi;
  od;
  dec:=function(g) # g = (base part) after (top part)
    local h;
    h:=T3PTop(3,c,g);
    return [List([1..3],i->(c*(i^(h^-1)-1)+1)^g-c*(i-1)-1),h];
  end;
  return List(reps,r->List(SmallGeneratingSet(r),dec));
end;;

T3PPBlocksAffine:=function(p,H)
local w,z,zv,V,all,q,mats,x,gens,bs,v,M,reps,raw,n,nq,g,o,units,mon,nr,act;
  w:=PrimitiveRootMod(p);
  units:=PermList(List([0..p-1],i->(i*w) mod p+1)); # x -> wx on 0,...,p-1
  z:=PermList(Concatenation([2..p],[1]));
  zv:=List([1..3],i->T3PElement(3,p,List([1..3],function(j)
       if i=j then return z;fi;return ();end),()));
  # monomial matrix describing the action of an element on F_p^3
  mon:=x->PermutationMat(x[2],3,GF(p))*DiagonalMat(List(x[1],e->(w*One(GF(p)))^e));
  all:=[];
  for q in T3PQuotients(p-1,H,false) do
    gens:=List(q,x->T3PElement(3,p,List(x[1],e->units^e),x[2]));
    mats:=List(q,mon);
    bs:=Filtered(MTX.BasesSubmodules(GModuleByMats(mats,3,GF(p))),v->Length(v)>0);
    # p does not divide the order of the quotient, so the extension splits.
    # Submodules are identified under the normalizer of the quotient group.
    bs:=List(bs,function(v) v:=MutableCopyMat(v);TriangulizeMat(v);
                return ImmutableMatrix(GF(p),v);end);
    if Length(Set(bs,Length))<Length(bs) then
      nr:=Normalizer(Group(Concatenation(
            List([1..3],i->DiagonalMat(List([1..3],function(j)
              if i=j then return w*One(GF(p));fi;return One(GF(p));end))),
            [PermutationMat((1,2,3),3,GF(p)),PermutationMat((1,2),3,GF(p))])),
          Group(mats));
      act:=function(v,a) v:=MutableCopyMat(v*a);TriangulizeMat(v);
             return ImmutableMatrix(GF(p),v);end;
      bs:=List(OrbitsDomain(nr,bs,act),o->o[1]);
    fi;
    for v in bs do
      M:=List(v,r->Product([1..3],i->zv[i]^IntFFE(r[i])));
      g:=Group(Concatenation(M,gens));
      Assert(1,IsTransitive(g,[1..3*p]));
      Add(all,g);
    od;
  od;
  return all;
end;;

T3PPBlocksSimple:=function(p,H)
local all,socles,i,g,T,N,c,a,q,diag,base,gens,x,res;
  all:=[];socles:=[];
  for i in [1..NrPrimitiveGroups(p)] do
    g:=PrimitiveGroup(p,i);
    # a nonabelian simple group is recognized once, as its own socle
    if not IsSolvableGroup(g) and IsSimpleGroup(g) then Add(socles,g);fi;
  od;
  for T in socles do
    N:=Normalizer(SymmetricGroup(p),T);c:=Index(N,T);
    if c=1 then a:=();else
      a:=First(Concatenation(GeneratorsOfGroup(N),AsList(RightTransversal(N,T))),
        x->First(DivisorsInt(c),d->x^d in T)=c);
      Assert(1,a<>fail); # N/T is cyclic
    fi;
    for diag in [false,true] do
      if diag then base:=List(GeneratorsOfGroup(T),t->T3PElement(3,p,[t,t,t],()));
      else base:=Concatenation(List([1..3],i->List(GeneratorsOfGroup(T),
             t->T3PElement(3,p,List([1..3],function(j)
               if i=j then return t;fi;return ();end),()))));fi;
      for q in T3PQuotients(c,H,diag) do
        gens:=List(q,x->T3PElement(3,p,List(x[1],e->a^e),x[2]));
        g:=Group(Concatenation(base,gens));
        Assert(1,IsTransitive(g,[1..3*p]));
        Add(all,g);
      od;
    od;
  od;
  return all;
end;;

#############################################################################
##
##  Blocks of size 3, p blocks
##
# First cohomology by linear algebra. The group is given by matrices mats
# for the generators of a presentation with relators rels (as lists of
# signed generator numbers); M is a list of vectors spanning a submodule of
# V=F^d. Returns one vector in V^r for each class of H^1(V/M): the i-th
# generator r_i is to be replaced by r_i*v_i.
T3PCocycles:=function(mats,rels,M,F)
local d,r,inv,pi,eqs,w,L,x,one,zero,blk,Z,B,row,i,j,v,vs,comp,bas,new;
  d:=Length(mats[1]);r:=Length(mats);one:=IdentityMat(d,F);
  inv:=List(mats,a->a^-1);
  if Length(M)=d then return [List([1..r],i->Zero(one[1]))];fi;
  if Length(M)=0 then pi:=one;
  else pi:=TransposedMat(NullspaceMat(TransposedMat(M)));fi; # kernel of pi is M
  blk:=function(i) # the i-th vector as a function of all r vectors
    local m;m:=NullMat(r*d,d,F);m{[(i-1)*d+1..i*d]}:=one;return m;end;
  blk:=List([1..r],blk);eqs:=List([1..r*d],i->[]);
  for w in rels do
    L:=NullMat(r*d,d,F);
    for x in w do
      if x>0 then L:=L*mats[x]+blk[x];
      else L:=(L-blk[-x])*inv[-x];fi;
    od;
    L:=L*pi;
    for i in [1..r*d] do Append(eqs[i],L[i]);od;
    # keep the system small
    if Length(eqs[1])>4*r*d then
      eqs:=BaseMat(TransposedMat(eqs));
      if Length(eqs)=0 then eqs:=List([1..r*d],i->[]);
      else eqs:=List(TransposedMat(eqs),ShallowCopy);fi;
    fi;
  od;
  if Length(eqs[1])=0 then Z:=IdentityMat(r*d,F);else Z:=NullspaceMat(eqs);fi;
  B:=List([1..d],j->Concatenation(List([1..r],i->one[j]-mats[i][j])));
  for i in [1..r] do for v in M do
    row:=ListWithIdenticalEntries(r*d,Zero(F));row{[(i-1)*d+1..i*d]}:=v;Add(B,row);
  od;od;
  bas:=BaseMat(B);comp:=[];
  for v in Z do
    new:=BaseMat(Concatenation(bas,[v]));
    if Length(new)>Length(bas) then Add(comp,v);bas:=new;fi;
  od;
  Assert(1,RankMat(Concatenation(Z,B))=Length(Z)); # coboundaries are cocycles
  if comp=[] then vs:=[ListWithIdenticalEntries(r*d,Zero(F))];
  else vs:=List(Tuples(Elements(F),Length(comp)),c->c*comp);fi;
  return List(vs,v->List([1..r],i->v{[(i-1)*d+1..i*d]}));
end;;

T3PPresentation:=function(H)
local iso,fp,fam,gens,rels;
  iso:=IsomorphismFpGroup(H);fp:=Range(iso);
  gens:=List(GeneratorsOfGroup(fp),x->PreImagesRepresentative(iso,x));
  rels:=List(RelatorsOfFpGroup(fp),LetterRepAssocWord);
  Assert(1,ForAll(rels,w->Product(w,function(x)
     if x>0 then return gens[x];fi;return gens[-x]^-1;end)=()));
  Assert(1,Size(Group(gens))=Size(H));
  return rec(gens:=gens,rels:=rels);
end;;

T3P3Blocks:=function(p,hi)
local H,pres,nh,F2,F3,s,z,sv,zv,vec2,vec3,id,perm2,D,e,r,j,lifts,dg,mats,dmats,M,
      all,f,g,tr,conj,reps,new,x,idn,key,keys,i,dup,mod3,small,base;
  H:=TransitiveGroup(p,hi);pres:=T3PPresentation(H);
  nh:=Normalizer(SymmetricGroup(p),H);
  F2:=GF(2);F3:=GF(3);s:=(2,3);z:=(1,2,3);id:=List([1..p],i->());
  base:=function(a,i)local l;l:=ShallowCopy(id);l[i]:=a;return T3PElement(p,3,l,());end;
  sv:=List([1..p],i->base(s,i));zv:=List([1..p],i->base(z,i));
  vec2:=v->Product([1..p],i->sv[i]^IntFFE(v[i]));
  vec3:=v->Product([1..p],i->zv[i]^IntFFE(v[i]));
  perm2:=List(pres.gens,h->PermutationMat(h,p,F2));
  all:=[];
  for D in MTX.BasesSubmodules(GModuleByMats(List(GeneratorsOfGroup(H),
             h->PermutationMat(h,p,F2)),p,F2)) do
    dg:=List(D,vec2);
    dmats:=List(D,v->DiagonalMat(List(v,x->(-One(F3))^IntFFE(x))));
    for e in T3PCocycles(perm2,pres.rels,D,F2) do
      # the quotient R in C_2 wr H
      lifts:=List([1..Length(e)],i->T3PElement(p,3,id,pres.gens[i])*vec2(e[i]));
      mats:=List([1..Length(e)],i->PermutationMat(pres.gens[i],p,F3)*
              DiagonalMat(List(e[i],x->(-One(F3))^IntFFE(x))));
      for M in MTX.BasesSubmodules(GModuleByMats(Concatenation(mats,dmats),p,F3)) do
        if Length(D)>0 then
          # H^1(R,V/M)=0; the kernel acts transitively on blocks only if M<>0
          if Length(M)>0 then f:=[List(lifts,x->0*[1..p]*One(F3))];else f:=[];fi;
        else f:=T3PCocycles(mats,pres.rels,M,F3);fi;
        for e in f do
          g:=Group(Concatenation(List(M,vec3),dg,
               List([1..Length(e)],i->lifts[i]*vec3(e[i]))));
          if IsTransitive(g,[1..3*p]) then
            Assert(1,Size(g)=3^Length(M)*2^Length(D)*Size(H));
            Add(all,rec(group:=g,d:=Length(D),m:=Length(M)));
          fi;
        od;
      od;
    od;
  od;
  # Identify groups conjugate under the lifts of N(H) and the scalar -1.
  tr:=List(RightTransversal(nh,H),h->T3PElement(p,3,id,h));
  conj:=Concatenation(tr,tr*Product(sv));
  reps:=[];
  for g in all do
    dup:=false;
    for x in reps do
      if x.d=g.d and x.m=g.m and Size(x.group)=Size(g.group) and
         ForAny(conj,c->ForAll(GeneratorsOfGroup(g.group),a->a^c in x.group)) then
        dup:=true;break;
      fi;
    od;
    if not dup then Add(reps,g);fi;
  od;
  Print("  3-blocks, top ",p,"T",hi,": raw ",Length(all),", reduced ",Length(reps),"\n");
  return List(reps,g->g.group);
end;;

#############################################################################
##
##  All transitive groups of degree 3p. Distinctness is tested separately.
##
T3PAll:=function(p)
local res,H,hi,l,g,i;
  res:=[];
  for hi in [1,2] do
    H:=TransitiveGroup(3,hi);
    l:=T3PPBlocksAffine(p,H);Print("  p-blocks affine, top 3T",hi,": ",Length(l),"\n");
    Append(res,List(l,g->rec(group:=g,family:="pblocks-affine",top:=hi)));
    l:=T3PPBlocksSimple(p,H);Print("  p-blocks simple, top 3T",hi,": ",Length(l),"\n");
    Append(res,List(l,g->rec(group:=g,family:="pblocks-simple",top:=hi)));
  od;
  for hi in [1..NrTransitiveGroups(p)] do
    l:=T3P3Blocks(p,hi);
    l:=Filtered(l,g->not ForAny(AllBlocks(g),b->Length(b)=p));
    Print("    without p-blocks: ",Length(l),"\n");
    Append(res,List(l,g->rec(group:=g,family:="3blocks",top:=hi)));
  od;
  for i in [1..NrPrimitiveGroups(3*p)] do
    Add(res,rec(group:=PrimitiveGroup(3*p,i),family:="primitive",top:=i));
  od;
  return res;
end;;
