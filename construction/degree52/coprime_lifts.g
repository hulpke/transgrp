# Inflation-restriction for a normal 2-subgroup of a monomial top group in characteristic 5.
T50CoprimeLifts:=function(b,t,M,p)
local N,pc,d,mats,mat,fixed,A,small,J,ep,cs;
  N:=PCore(t,2);if Size(N)=1 then return fail;fi;
  pc:=Pcgs(b);d:=Length(pc);
  mats:=List(GeneratorsOfGroup(N),a->List(pc,z->List(ExponentsOfPcElement(pc,z^a),i->i*One(GF(p)))));
  mat:=List([1..d],j->Concatenation(List(mats,A->A[j]-IdentityMat(d,GF(p))[j])));
  fixed:=NullspaceMat(mat);A:=T50VectorGroup(fixed,pc);
  if Size(A)=1 then return [ClosureGroup(M,t)];fi;
  small:=ClosureGroup(A,t);J:=ClosureGroup(Intersection(M,A),N);
  Assert(1,IsNormal(small,J));ep:=NaturalHomomorphismByNormalSubgroup(small,J);
  cs:=ComplementClassesRepresentatives(Image(ep),Image(ep,A));
  return List(cs,c->ClosureGroup(M,PreImage(ep,c)));
end;;
