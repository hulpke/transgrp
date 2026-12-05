Read("output/transitive50/load_all.g");;
(function()
local hi,si,h;
for hi in [1..211] do
 T50BinaryFast(25,hi,"output/transitive50/data");
 T50TwoBlocks(25,hi,"output/transitive50/data");
od;
for hi in [1..45] do
 h:=TransitiveGroup(10,hi);
 if not ForAny(AllBlocks(h),b->Length(b)=5) then
  T50Affine(5,10,hi,"output/transitive50/data",[2,25]);
  T50SimpleCase(5,10,4,hi,"output/transitive50/data",[2,25]);
 fi;
od;
for si in [1,3,8] do for hi in [1..5] do
 T50SimpleCase(10,5,si,hi,"output/transitive50/data",[2,5,25]);
od;od;
end)();
Read("output/transitive50/assemble50.g");
