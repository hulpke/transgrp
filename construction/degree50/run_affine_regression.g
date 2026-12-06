Read("output/transitive50/load_all.g");;
(function()
local all,hi,known,ids;
all:=[];
for hi in [1..5] do Append(all,T50Affine(5,4,hi,"output/transitive50/regression_data/affine",[]));od;
known:=Filtered([1..NrTransitiveGroups(20)],function(i)
local g,b,bs,k;
g:=TransitiveGroup(20,i);
for b in AllBlocks(g) do
 if Length(b)=5 then bs:=Orbit(g,b,OnSets);k:=Kernel(ActionHomomorphism(g,bs,OnSets));
 if Size(Action(k,b)) in [5,10,20] then return true;fi;fi;
od;return false;end);
ids:=List(all,TransitiveIdentification);
Assert(1,Length(ids)=Length(known) and Set(ids)=known);
Print("VERIFIED fresh affine degree20 catalogue bijection=",Length(ids),"\n");
end)();QUIT;
