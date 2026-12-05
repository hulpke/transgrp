(function()
local meta,counts,s,i,row;
meta:=ReadAsFunction("output/transitive50/data/metadata_degree50.g")();
counts:=ReadAsFunction("output/transitive50/data/counts_degree50.g")();
s:=OutputTextFile("output/transitive50/counts.csv",false);SetPrintFormattingStatus(s,false);
PrintTo(s,"family,count\n");for row in counts do PrintTo(s,row[1],",",row[2],"\n");od;CloseStream(s);
s:=OutputTextFile("output/transitive50/groups50.csv",false);SetPrintFormattingStatus(s,false);
PrintTo(s,"index,family,source_id,socle_source_id,order,block_sizes\n");
for i in [1..Length(meta)] do
 row:=meta[i];PrintTo(s,i,",",row[1],",",row[2],",",row[3],",",row[4],",\"",row[5],"\"\n");
od;CloseStream(s);
end)();
