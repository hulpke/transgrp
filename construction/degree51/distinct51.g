# Pairwise non-conjugacy in S_51 of the 245 groups TransitiveGroup(51,i) of
# the library. Groups are separated by invariants of the permutation action;
# the remaining pairs are tested with IsConjugate.
LoadPackage("transgrp");;
(function()
local n,dom,inv,i,g,cl,c,k,pr,t,ok,res;
  n:=51;dom:=[1..n];t:=Runtime();inv:=[];
  for i in [1..NrTransitiveGroups(n)] do
    g:=TransitiveGroup(n,i);
    Add(inv,[Size(g),TRANSProperties(n,i){[2,3,4,6,7,8]},
      SortedList(List(AllBlocks(g),function(b)local o;
        o:=Set(Orbit(g,Set(b),OnSets));
        return [Length(b),TransitiveIdentification(Action(g,o,OnSets))];end)),
      List(DerivedSeriesOfGroup(g),Size),AbelianInvariants(g)]);
  od;
  cl:=Filtered(Collected(inv),x->x[2]>1);
  Print("groups ",Length(inv),", invariant values ",Length(Set(inv)),
    ", groups not separated ",Sum(cl,x->x[2])," in ",Length(cl)," sets, ms=",Runtime()-t,"\n");
  ok:=true;
  for c in cl do
    k:=Filtered([1..Length(inv)],i->inv[i]=c[1]);
    for pr in Combinations(k,2) do
      t:=Runtime();
      res:=IsConjugate(SymmetricGroup(n),TransitiveGroup(n,pr[1]),TransitiveGroup(n,pr[2]));
      Print("  ",pr," size ",c[1][1]," conjugate ",res," ms=",Runtime()-t,"\n");
      if res then ok:=false;fi;
    od;
  od;
  Print("DEGREE 51 PAIRWISE NONCONJUGATE: ",ok,"\n");
end)();
QUIT;
