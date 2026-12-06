# Only self-dual subdirect products can be kernels of a transitive two-block group.
T50SelfDualKernels:=function(l,nl,n)
local normals,orbs,N,nn,ep,Q,aut,gamma,P,acts,a,alpha,A,dcs,dc,phi,
      q,g1,g2,gens,K,ans,emb1,emb2,d;
  # GAP library method; the CRISP method fails on some solvable groups of degree 26
  normals:=NormalSubgroupsCalc(l);orbs:=OrbitsDomain(nl,normals,OnPoints);ans:=[];
  d:=DirectProduct(nl,nl);emb1:=Embedding(d,1);emb2:=Embedding(d,2);
  for N in List(orbs,o->o[1]) do
    nn:=Stabilizer(nl,N,OnPoints);ep:=NaturalHomomorphismByNormalSubgroup(l,N);Q:=Image(ep);
    aut:=AutomorphismGroup(Q);gamma:=IsomorphismPermGroup(aut);P:=Image(gamma);acts:=[];
    for a in GeneratorsOfGroup(nn) do
      alpha:=GroupHomomorphismByImagesNC(Q,Q,List(GeneratorsOfGroup(l),g->Image(ep,g)),
        List(GeneratorsOfGroup(l),g->Image(ep,g^a)));
      SetFilterObj(alpha,IsMultiplicativeElementWithInverse);Add(acts,Image(gamma,alpha));
    od;
    A:=Group(Concatenation([One(P)],acts));dcs:=DoubleCosets(P,A,A);
    for dc in dcs do
      if Representative(dc)^-1 in dc then
        phi:=PreImagesRepresentative(gamma,Representative(dc));
        gens:=Concatenation(List(GeneratorsOfGroup(N),g->Image(emb1,g)),
          List(GeneratorsOfGroup(N),g->Image(emb2,g)));
        for q in GeneratorsOfGroup(Q) do
          g1:=PreImagesRepresentative(ep,q);g2:=PreImagesRepresentative(ep,Image(phi,q));
          Add(gens,Image(emb1,g1)*Image(emb2,g2));
        od;
        K:=Group(Concatenation([()],gens));Assert(1,Size(K)=Size(N)^2*Size(Q));Add(ans,K);
      fi;
    od;
  od;
  return ans;
end;;
