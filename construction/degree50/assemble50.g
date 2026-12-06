Read("output/transitive50/common.g");;
(function()
local all,meta,counts,rows,hi,si,h,gs,g,bs,path,i,family,add,prim,twoRaw,start,binaryOverlap;
start:=Runtime();all:=[];meta:=[];counts:=[];twoRaw:=0;
add:=function(family,hi,si,groups)
local g,bs;
for g in groups do
 Assert(1,IsTransitive(g,[1..50]));bs:=AllBlocks(g);
 Add(all,g);Add(meta,[family,hi,si,Size(g),SortedList(List(bs,Length))]);
od;
end;
for hi in [1..211] do
 path:=Concatenation("output/transitive50/data/binary_stats_n25_h",String(hi),".g");Assert(1,IsExistingFile(path));
 gs:=T50Load(Concatenation("output/transitive50/data/binary_n25_h",String(hi),".g"));
 Assert(1,Length(gs)=ReadAsFunction(path)()[5]);add("binary",hi,0,gs);
od;
binaryOverlap:=Number(meta,r->25 in r[5]);
Add(counts,["binary",Length(all)]);i:=Length(all);
for hi in [1..211] do
 path:=Concatenation("output/transitive50/data/two_stats_n25_l",String(hi),".g");Assert(1,IsExistingFile(path));
 gs:=T50Load(Concatenation("output/transitive50/data/two_blocks_n25_l",String(hi),".g"));
 Assert(1,Length(gs)=ReadAsFunction(path)()[4]);twoRaw:=twoRaw+Length(gs);
 gs:=Filtered(gs,g->not ForAny(AllBlocks(g),b->Length(b)=2));add("two25",hi,0,gs);
od;
Assert(1,twoRaw-(Length(all)-i)=binaryOverlap);
Add(counts,["two25",Length(all)-i]);i:=Length(all);
for hi in [1..45] do
 h:=TransitiveGroup(10,hi);
 if not ForAny(AllBlocks(h),b->Length(b)=5) then
 path:=Concatenation("output/transitive50/data/affine_stats_p5_n10_h",String(hi),".g");Assert(1,IsExistingFile(path));
 gs:=T50Load(Concatenation("output/transitive50/data/affine_p5_n10_h",String(hi),".g"));
 Assert(1,Length(gs)=ReadAsFunction(path)()[5]);add("affine5",hi,0,gs);
 fi;
od;
Add(counts,["affine5",Length(all)-i]);i:=Length(all);
for hi in [1..45] do
 h:=TransitiveGroup(10,hi);
 if not ForAny(AllBlocks(h),b->Length(b)=5) then
 path:=Concatenation("output/transitive50/data/simple_stats_m5_n10_s4_h",String(hi),".g");Assert(1,IsExistingFile(path));
 gs:=T50Load(Concatenation("output/transitive50/data/simple_m5_n10_s4_h",String(hi),".g"));
 Assert(1,Length(gs)=ReadAsFunction(path)()[5]);add("simple5",hi,4,gs);
 fi;
od;
Add(counts,["simple5",Length(all)-i]);i:=Length(all);
for si in [1,3,8] do for hi in [1..5] do
 path:=Concatenation("output/transitive50/data/simple_stats_m10_n5_s",String(si),"_h",String(hi),".g");Assert(1,IsExistingFile(path));
 gs:=T50Load(Concatenation("output/transitive50/data/simple_m10_n5_s",String(si),"_h",String(hi),".g"));
 Assert(1,Length(gs)=ReadAsFunction(path)()[5]);add("simple10",hi,si,gs);
od;od;
Add(counts,["simple10",Length(all)-i]);i:=Length(all);
for hi in [1..NrPrimitiveGroups(50)] do add("primitive",hi,0,[PrimitiveGroup(50,hi)]);od;
Add(counts,["primitive",Length(all)-i]);
T50Dump("output/transitive50/data/transitive_degree50.g",all,50);
PrintTo("output/transitive50/data/metadata_degree50.g","return ",meta,";\n");
PrintTo("output/transitive50/data/counts_degree50.g","return ",counts,";\n");
Read("output/transitive50/write_inventory.g");
Print("ASSEMBLED ",Length(all)," classes: ",counts,"; two25 raw=",twoRaw," ms=",Runtime()-start,"\n");
end)();QUIT;
