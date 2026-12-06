Read("output/transitive50/two_blocks.g");;
(function()
local n,all,hi,known,ids;
for n in [3,5,7,9] do
 all:=[];for hi in [1..NrTransitiveGroups(n)] do Append(all,T50TwoBlocks(n,hi,"output/transitive50/data"));od;
 known:=Filtered([1..NrTransitiveGroups(2*n)],i->ForAny(AllBlocks(TransitiveGroup(2*n,i)),b->Length(b)=n));
 ids:=List(all,TransitiveIdentification);
 Assert(1,Length(ids)=Length(known) and Set(ids)=known);
 Print("VERIFIED two-block degree=",2*n," catalogue bijection=",Length(ids),"\n");
od;
end)();QUIT;
