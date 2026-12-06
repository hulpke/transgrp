# Input files for conversion/props.g: splits all_n52.g (written by
# degree52/run52.sh) into files of 250 groups and writes the groups of
# degree 53 (= PrimitiveGroup(53,i)) in the same format.
LoadPackage("primgrp");;
(function()
local lst,n,a,b,out,f,i,g;
  lst:=ReadAsFunction("all_n52.g")();
  n:=Length(lst);Print("degree 52: ",n," groups\n");
  for a in [1,251..250*QuoInt(n-1,250)+1] do
    b:=Minimum(a+249,n);
    f:=Concatenation("in/d52-groups-",String(a+100000){[2..6]},"-",String(b+100000){[2..6]},".g");
    out:=OutputTextFile(f,false);SetPrintFormattingStatus(out,false);
    AppendTo(out,"return ",lst{[a..b]},";\n");CloseStream(out);
  od;
  out:=OutputTextFile("in/d53-groups-00001-00008.g",false);SetPrintFormattingStatus(out,false);
  AppendTo(out,"return [\n");
  for i in [1..NrPrimitiveGroups(53)] do
    g:=PrimitiveGroup(53,i);
    AppendTo(out,List(GeneratorsOfGroup(g),x->ListPerm(x,53)),",\n");
  od;
  AppendTo(out,"];\n");CloseStream(out);
  Print("degree 53: ",NrPrimitiveGroups(53)," groups, sizes ",List([1..NrPrimitiveGroups(53)],i->Size(PrimitiveGroup(53,i))),"\n");
end)();
QUIT;
