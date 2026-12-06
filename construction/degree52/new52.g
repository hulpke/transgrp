# Writes the group of degree 52 with top V_4 and kernel PSL(3,3)^2 on two
# twisted strips (order 126157824), which run52.sh without the twisted
# strips of T52Simple did not construct, as input for conversion/props.g.
OUT:="tw";;
Read("d52lib.g");;
l:=Filtered(T52Simple(13,4,7,2,OUT,[2]),g->T52NrSystems(g,26)>1 and Size(g)=126157824);;
Assert(0,Length(l)=1);
out:=OutputTextFile("d52-groups-06520-06520.g",false);;
SetPrintFormattingStatus(out,false);;
AppendTo(out,"return ",[List(GeneratorsOfGroup(l[1]),a->ListPerm(a,52))],";\n");;
CloseStream(out);;
QUIT;
