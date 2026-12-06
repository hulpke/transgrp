Read("output/transitive50/common.g");;Read("output/transitive50/base_normalizer.g");;Read("output/transitive50/cohomology_fusion.g");;Read("output/transitive50/integer_fusion.g");;Read("output/transitive50/sections.g");;Read("output/transitive50/simple.g");;
(function()
local n,hi,all,known,si,ids;
for n in [3,5,7,9] do
 all:=[];
 for hi in [1..NrTransitiveGroups(n)] do Append(all,T50BinaryFast(n,hi,"output/transitive50/data"));od;
 known:=Filtered([1..NrTransitiveGroups(2*n)],i->ForAny(AllBlocks(TransitiveGroup(2*n,i)),b->Length(b)=2));
 ids:=List(all,TransitiveIdentification);
 Assert(1,Length(ids)=Length(known) and Set(ids)=known);
 Print("VERIFIED binary degree=",2*n," bijection=",Length(ids),"\n");
od;
all:=[];
for si in [1,3,8] do for hi in [1..2] do
 Append(all,T50SimpleCase(10,3,si,hi,"output/transitive50/data",[2,3,5,6,15]));
od;od;
known:=Filtered([1..NrTransitiveGroups(30)],function(i)
local bs;bs:=AllBlocks(TransitiveGroup(30,i));return Length(bs)>0 and Minimum(List(bs,Length))=10;end);
ids:=List(all,TransitiveIdentification);
Assert(1,Length(ids)=Length(known) and Set(ids)=known);
Print("VERIFIED primitive-local degree30 bijection=",Length(ids),"\n");
end)();QUIT;
