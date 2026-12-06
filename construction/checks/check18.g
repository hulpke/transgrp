# The complete degree-50 pipeline for degree 2*3^2 = 18, same case split:
# pairs, two blocks of size 9, minimal blocks of size 3, minimal blocks of
# size 6, primitive. Compared with the TransGrp library.
Read("output/transitive50/load_all.g");;
(function()
local d,fam,add,hi,si,l,tops,ids,t;
  d:="check18data";fam:=[];t:=Runtime();
  add:=function(name,l) Append(fam,List(l,g->[name,g]));end;
  for hi in [1..34] do add("binary",T50BinaryFast(9,hi,d));od;
  for hi in [1..34] do
    add("two9",Filtered(T50TwoBlocks(9,hi,d),g->not ForAny(AllBlocks(g),b->Length(b)=2)));
  od;
  tops:=Filtered([1..16],hi->not ForAny(AllBlocks(TransitiveGroup(6,hi)),b->Length(b)=3));
  Print("tops of degree 6 without blocks of size 3: ",tops,"\n");
  for hi in tops do add("affine3",T50Affine(3,6,hi,d,[2,9]));od;
  for si in [1,3] do for hi in [1,2] do add("simple6",T50SimpleCase(6,3,si,hi,d,[2,3,9]));od;od;
  add("primitive",List([1..NrPrimitiveGroups(18)],i->PrimitiveGroup(18,i)));
  for l in Set(fam,x->x[1]) do Print(l," ",Number(fam,x->x[1]=l),"\n");od;
  ids:=List(fam,x->TransitiveIdentification(x[2]));
  Print("DEGREE 18 total ",Length(ids)," library ",NrTransitiveGroups(18),
    " bijection ",SortedList(ids)=[1..NrTransitiveGroups(18)]," ms=",Runtime()-t,"\n");
end)();
