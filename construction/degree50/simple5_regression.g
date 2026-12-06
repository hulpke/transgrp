# Repository driver completing the reported nonabelian local degree-5 check.
# Run in a prepared degree-50 calculation directory.
Read("output/transitive50/load_all.g");;
(function()
local all,hi,known,ids;
all:=[];
for hi in [1..5] do
 Append(all,T50SimpleCase(5,4,4,hi,"output/transitive50/data",[]));
od;
known:=Filtered([1..NrTransitiveGroups(20)],function(i)
local g,b,bs,k;
g:=TransitiveGroup(20,i);
for b in AllBlocks(g) do
 if Length(b)=5 then
  bs:=Orbit(g,b,OnSets);k:=Kernel(ActionHomomorphism(g,bs,OnSets));
  if Size(Action(k,b)) in [60,120] then return true;fi;
 fi;
od;return false;end);
ids:=List(all,TransitiveIdentification);
Assert(1,Length(ids)=81 and Length(ids)=Length(known) and Set(ids)=known);
Print("VERIFIED nonabelian-local degree20 catalogue bijection=",Length(ids),"\n");
end)();QUIT;
