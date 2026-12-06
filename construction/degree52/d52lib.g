# Transitive groups of degree 4p (p an odd prime > 3), built on the degree-50
# routines. Case distinction by block systems:
#   P  a system of blocks of size 2                      (T50BinaryFast, top degree 2p)
#   T  no blocks of size 2, two blocks of size 2p        (T50TwoBlocks)
#   F  no blocks of size 2 or 2p, blocks of size 4        (T52Fours, local A4 or S4)
#   Q  no blocks of size 2, 4 or 2p, blocks of size p     (T50Affine, T52Simple; top A4 or S4)
#   primitive groups from PrimGrp.
Read("common.g");; Read("base_normalizer.g");; Read("cohomology_fusion.g");;
Read("integer_fusion.g");; Read("sections52b.g");; Read("cyclic_cocycles.g");;
Read("coprime_lifts.g");; Read("affine52.g");; Read("simple.g");;
Read("selfdual.g");; Read("two_blocks52.g");; Read("lincompl.g");; Read("sections52c.g");;
Read("label.g");; Read("sections52d.g");;
if not IsBound(OUT) then OUT:="out";fi;

T52HasBlocks:=function(g,sizes)
  return ForAny(AllBlocks(g),b->Length(b) in sizes);
end;;

T52NrSystems:=function(g,size)
local n,c,q,N;
  n:=LargestMovedPoint(g);
  if size=2 then
    # pair systems <-> involutions of the (semiregular) centralizer in S_n
    c:=Centralizer(SymmetricGroup(n),g);
    return Number(c,x->Order(x)=2);
  elif 2*size=n then
    # systems of two blocks <-> index-2 subgroups containing a point stabilizer
    N:=NormalClosure(g,Stabilizer(g,1));
    q:=Number(AbelianInvariants(g/N),a->a mod 2=0);
    return 2^q-1;
  fi;
  return Number(AllBlocks(g),b->Length(b)=size);
end;;

# Nonabelian simple local socle s with N_{S_m}(s)=s (PSL(3,3) in degree 13).
# The kernel is a product N of strips; on a strip S of blocks it is the
# subgroup {(beta_i(t))_{i in S} : t in s} for automorphisms beta_i of s,
# normalized by beta_{first}=id. Since N_{S_m}(s)=s, only the classes of the
# beta_i in Out(s) matter and different classes are not conjugate by a
# relabelling of the blocks (the twist exchanges for PSL(3,3) the actions on
# points and on lines). Above H the group is determined: N_W(N) meets the base
# s^n exactly in N (s has trivial centre), so G is the preimage of H.
# Returns, for every H-invariant strip partition up to N(H) and every twist
# pattern compatible with H, the group G (if transitive and without blocks of
# the sizes in exclude); conjugate patterns are identified afterwards.
T52Simple:=function(m,n,si,hi,outdir,exclude)
local s,nl,h,nh,parts,orbs,p,all,gs,A,inn,auts,cls,nout,mul,inv,Make,pats,pat,
      strips,tuples,c,np,key,keys,g,a,x;
  s:=Socle(PrimitiveGroup(m,si));nl:=Normalizer(SymmetricGroup(m),s);
  if Size(nl)>Size(s) then return T50SimpleCase(m,n,si,hi,outdir,exclude);fi;
  h:=TransitiveGroup(n,hi);nh:=T50FullNormalizer(h,n);gs:=GeneratorsOfGroup(s);
  A:=AutomorphismGroup(s);inn:=InnerAutomorphismsAutomorphismGroup(A);
  auts:=Concatenation([IdentityMapping(s)],
    Filtered(List(RightTransversal(A,inn),x->x),x->not x in inn));
  nout:=Length(auts);
  cls:=function(f) # class of an automorphism in Out(s), as index into auts
    return First([1..nout],k->f*InverseGeneralMapping(auts[k]) in inn);end;
  mul:=List([1..nout],k->List([1..nout],l->cls(auts[k]*auts[l])));
  inv:=List([1..nout],k->cls(InverseGeneralMapping(auts[k])));
  # G for the partition p and classes pat[i] on the blocks, or fail if the
  # pattern is not invariant under H
  Make:=function(p,pat)
  local beta,ngens,lifts,pi,b,S,i0,phi,i,gam,r,G,N;
    beta:=List(pat,k->auts[k]);ngens:=[];
    for S in p do
      Append(ngens,List(gs,t->Product(S,i->T50SingleLocal(n,m,i,Image(beta[i],t)))));
    od;
    N:=Group(ngens);lifts:=[];
    for pi in GeneratorsOfGroup(h) do
      b:=List([1..n],i->());
      for S in p do
        i0:=S[1];phi:=beta[i0]*InverseGeneralMapping(beta[i0^pi]);
        for i in S do
          gam:=InverseGeneralMapping(beta[i])*phi*beta[i^pi];
          r:=RepresentativeAction(s,gs,List(gs,t->Image(gam,t)),OnTuples);
          if r=fail then return fail;fi;
          b[i^pi]:=r;
        od;
      od;
      Add(lifts,T50Lift(n,m,pi)*Product([1..n],j->T50SingleLocal(n,m,j,b[j])));
    od;
    G:=ClosureGroup(N,lifts);
    Assert(0,ForAll(lifts,x->N^x=N) and Size(G)=Size(N)*Size(h));
    return G;
  end;
  parts:=[List([1..n],i->[i]),[[1..n]]];
  for a in AllBlocks(h) do Add(parts,Set(Orbit(h,a,OnSets)));od;
  parts:=Set(parts);orbs:=OrbitsDomain(nh,parts,T50OnPartition);all:=[];
  for p in List(orbs,o->o[1]) do
    np:=Stabilizer(nh,p,T50OnPartition);
    # twist patterns with class 1 (identity) on the first block of each strip
    tuples:=Tuples([1..nout],n-Length(p));pats:=[];
    for c in tuples do
      pat:=ListWithIdenticalEntries(n,1);x:=0;
      for strips in p do for a in strips{[2..Length(strips)]} do x:=x+1;pat[a]:=c[x];od;od;
      Add(pats,pat);
    od;
    # identify patterns that differ by an element of N(H) fixing p
    key:=function(pat,y) # pattern moved by y, renormalized on every strip
      local q,S,f;
      q:=[];for a in [1..n] do q[a^y]:=pat[a];od;
      for S in p do f:=inv[q[S[1]]];for a in S do q[a]:=mul[f][q[a]];od;od;
      return q;
    end;
    keys:=[];
    for pat in pats do
      if not ForAny(np,y->key(pat,y) in keys) then
        Add(keys,pat);g:=Make(p,pat);
        if g<>fail and IsTransitive(g,[1..m*n]) and not T52HasBlocks(g,exclude) then
          Add(all,g);
        fi;
      fi;
    od;
  od;
  Print("simple-trivial m=",m," n=",n," S=",si," H=",hi," classes=",Length(all),"\n");
  return all;
end;;

# Blocks of size 4 with local group A4 or S4 = AGL(2,2).
# Points of block i (0-based) are 4i+1+c, c=x1+2*x2 for the vector (x1,x2) in F_2^2.
# The image R of G in GL(2,2) wr H = S3 wr H acts on the 3p nonzero vectors
# (local point a=1,2,3 <-> (1,0),(0,1),(1,1)); it is a transitive group of degree 3p
# with a system of p blocks of size 3.

# Normalizer of a transitive group R in S_n via Aut(R): an automorphism is
# induced by a permutation iff it maps a point stabilizer to a conjugate; the
# kernel of N_{S_n}(R) -> Aut(R) is the centralizer.
T52NormalizerSym:=function(R,n)
local A,inn,st,gens,a,img,r,b,reps,pi,i;
  if IsSolvableGroup(R) then return Normalizer(SymmetricGroup(n),R);fi;
  A:=AutomorphismGroup(R);inn:=InnerAutomorphismsAutomorphismGroup(A);
  st:=Stabilizer(R,1);
  gens:=Concatenation(GeneratorsOfGroup(R),GeneratorsOfGroup(Centralizer(SymmetricGroup(n),R)));
  reps:=List([1..n],i->RepresentativeAction(R,1,i));
  for a in RightTransversal(A,inn) do
    img:=Image(a,st);r:=RepresentativeAction(R,img,st);
    if r<>fail then
      b:=a*ConjugatorAutomorphism(R,r);
      Assert(0,Image(b,st)=st);
      pi:=PermList(List([1..n],i->1^Image(b,reps[i])));
      Assert(0,ForAll(GeneratorsOfGroup(R),g->g^pi in R));
      Add(gens,pi);
    fi;
  od;
  return Group(gens);
end;;
T52LocalVec:=[[1,0],[0,1],[1,1]]*Z(2);;
T52Mat:=function(p,r)
local mat,i,j,k,a,b;
  mat:=NullMat(2*p,2*p,GF(2));
  for i in [0..p-1] do
    for k in [1,2] do
      a:=3*i+k;b:=a^r;j:=QuoInt(b-1,3);
      mat[2*i+k]{[2*j+1,2*j+2]}:=T52LocalVec[(b-1) mod 3+1];
    od;
  od;
  return mat;
end;;
T52Lift:=function(p,r)
local mat,img,i,c,x,y,j;
  mat:=T52Mat(p,r);img:=[];
  for i in [0..p-1] do
    j:=QuoInt((3*i+1)^r-1,3);
    for c in [0..3] do
      x:=ListWithIdenticalEntries(2*p,0*Z(2));
      x[2*i+1]:=(c mod 2)*Z(2)^0;x[2*i+2]:=QuoInt(c,2)*Z(2)^0;
      y:=x*mat;
      Add(img,4*j+1+IntFFE(y[2*j+1])+2*IntFFE(y[2*j+2]));
    od;
  od;
  return PermList(img);
end;;
T52Translations:=function(p)
local z,i,k;
  z:=[];
  for i in [0..p-1] do
    for k in [1,2] do
      Add(z,PermList(List([0..4*p-1],function(q)
        local c;
        if QuoInt(q,4)<>i then return q+1;fi;
        c:=q mod 4;
        if k=1 then return 4*i+1+((c mod 2+1) mod 2)+2*QuoInt(c,2);fi;
        return 4*i+1+(c mod 2)+2*((QuoInt(c,2)+1) mod 2);
      end)));
    od;
  od;
  return z;
end;;
T52OnMatBasis:=function(p)
  return function(v,a)
  local u;
    if Length(v)=0 then return [];fi;
    u:=v*T52Mat(p,a);TriangulizeMat(u);
    return ImmutableMatrix(GF(2),u);
  end;
end;;
T52Fours:=function(p,outdir)
local n,sw,z,V,all,stats,i,R0,sys,reps,nr0,s,perm,R,base,mats,module,bs,nr,act,orbs,
      t,w,D3,v,M,ns,raw,ep,u,a,cs,st,g,start,cnt,blocks,pres;
  start:=Runtime();n:=4*p;
  sw:=WreathProduct(SymmetricGroup(3),SymmetricGroup(p));
  base:=Group(Concatenation(List([0..p-1],i->[(3*i+1,3*i+2),(3*i+1,3*i+2,3*i+3)])));
  z:=T52Translations(p);V:=Group(z);all:=[];stats:=[];
  Assert(1,Size(V)=2^(2*p) and ForAll(z,x->Order(x)=2));
  for i in [1..NrTransitiveGroups(3*p)] do
    if IsExistingFile(Concatenation(outdir,"/fours_p",String(p),"_r",String(i),".g")) then
      Append(all,T50Load(Concatenation(outdir,"/fours_p",String(p),"_r",String(i),".g")));
      continue;
    fi;
    cnt:=Length(all);
    Print("  R ",i," size ",Size(TransitiveGroup(3*p,i))," ms=",Runtime()-start,"\n");
    R0:=TransitiveGroup(3*p,i);
    blocks:=Filtered(AllBlocks(R0),b->Length(b)=3);
    if Length(blocks)=0 then T50Dump(Concatenation(outdir,"/fours_p",String(p),"_r",String(i),".g"),[],n);continue;fi;
    sys:=List(blocks,b->Set(Orbit(R0,Set(b),OnSets)));
    if Length(sys)>1 then
      nr0:=Normalizer(SymmetricGroup(3*p),R0);
      reps:=List(OrbitsDomain(nr0,sys,function(x,a)return Set(x,y->OnSets(y,a));end),o->o[1]);
    else reps:=sys;fi;
    for s in reps do
      perm:=MappingPermListList(Concatenation(s),[1..3*p]);R:=R0^perm;
      Assert(0,IsSubgroup(sw,R));
      Assert(1,ForAll([0..p-1],j->OnSets([3*j+1..3*j+3],R.1) in List([0..p-1],l->[3*l+1..3*l+3])));
      mats:=List(GeneratorsOfGroup(R),r->T52Mat(p,r));
      module:=GModuleByMats(mats,GF(2));
      bs:=MTX.BasesSubmodules(module);
      # normalizer in S3 wr S_p: in S_3p, then stabilizer of the block partition
      nr:=Stabilizer(T52NormalizerSym(R,3*p),List([0..p-1],j->[3*j+1..3*j+3]),OnSetsSets);
      act:=T52OnMatBasis(p);
      orbs:=List(OrbitsDomain(nr,bs,act),o->o[1]);
      t:=Group(List(GeneratorsOfGroup(R),r->T52Lift(p,r)));
      Assert(1,Size(t)=Size(R));
      w:=ClosureGroup(V,t);
      D3:=PCore(Intersection(R,base),3);pres:=fail;
      for v in orbs do
        M:=T50VectorGroup(v,z);
        if Size(D3)>1 or Length(v)=2*p then
          # O_3 of the base part has no fixed points on V/M: H^1=0, split
          raw:=[ClosureGroup(M,t)];
        else
          if pres=fail then pres:=T52Presentation(R);fi;
          raw:=T52LinComplGen(2*p,List(pres.gens,r->T52Mat(p,r)),
            List(pres.gens,r->T52Lift(p,r)),pres.rels,v,z);
        fi;
        raw:=Filtered(raw,g->IsTransitive(g,[1..n]));
        for g in raw do Assert(1,Intersection(g,V)=M and Size(g)=Size(M)*Size(R));od;
        ns:=Stabilizer(nr,v,act);
        st:=Group(Concatenation([()],List(GeneratorsOfGroup(ns),r->T52Lift(p,r))));
        raw:=T50FuseCohomology(V,t,st,M,raw,2);
        for g in raw do
          if not T52HasBlocks(g,[2,2*p]) then Add(all,g);fi;
        od;
      od;
      Print("    system: modules ",Length(bs)," orbits ",Length(orbs)," ms=",Runtime()-start,"\n");
    od;
    T50Dump(Concatenation(outdir,"/fours_p",String(p),"_r",String(i),".g"),all{[cnt+1..Length(all)]},n);
  od;
  T50Dump(Concatenation(outdir,"/fours_p",String(p),".g"),all,n);
  Print("fours p=",p," classes=",Length(all)," ms=",Runtime()-start,"\n");
  return all;
end;;

# A group with several systems of the given block size occurs once for each
# normalizer orbit of such systems; remove these repetitions by conjugacy tests.
T52Dedupe:=function(groups,size,n)
local single,multi,reps,keys,g,key,dup,i,s;
  s:=SymmetricGroup(n);single:=[];multi:=[];
  for g in groups do
    if T52NrSystems(g,size)>1 then Add(multi,g);else Add(single,g);fi;
    if (Length(single)+Length(multi)) mod 200=0 then
      Print("  counted ",Length(single)+Length(multi),"/",Length(groups)," multi ",Length(multi),"\n");
    fi;
  od;
  Print("  ",Length(multi)," groups with several systems of size ",size,"\n");
  reps:=[];keys:=[];
  for g in multi do
    key:=[Size(g),CntOp(g,OrbitsDomain(g,TransCombinat([1..n],2),OnSets),OnSets)];
    dup:=false;
    for i in [1..Length(reps)] do
      if keys[i]=key and IsConjugate(s,g,reps[i]) then dup:=true;break;fi;
    od;
    if not dup then Add(reps,g);Add(keys,key);fi;
  od;
  Print("dedupe size ",size,": ",Length(single)," unique, ",Length(multi),
    " with several systems -> ",Length(reps),"\n");
  return Concatenation(single,reps);
end;;

# Groups without blocks of size 2 and with several systems of two blocks of
# size 2p: two such systems intersect in a system of four blocks of size p on
# which G acts as V_4 (the only transitive group of degree 4 with more than one
# system of blocks of size 2); that system is unique. Constructed directly,
# each group once.
T52TwoBlocksMulti:=function(p,out)
local grp,sis,si;
  grp:=T50Affine(p,4,2,out,[2]);
  sis:=Filtered([1..NrPrimitiveGroups(p)],i->not IsSolvableGroup(PrimitiveGroup(p,i))
    and Socle(PrimitiveGroup(p,i))=PrimitiveGroup(p,i));
  for si in sis do Append(grp,T52Simple(p,4,si,2,out,[2]));od;
  grp:=Filtered(grp,g->T52NrSystems(g,2*p)>1);
  return grp;
end;;
