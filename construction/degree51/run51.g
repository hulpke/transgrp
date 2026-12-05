Read("threep.g");
(function()
local res,t,fam,f;
  t:=Runtime();res:=T3PAll(17);
  for f in Set(res,r->r.family) do Print(f," ",Number(res,r->r.family=f),"\n");od;
  Print("degree 51: constructed ",Length(res)," ms=",Runtime()-t,"\n");
  f:=OutputTextFile("raw51.g",false);SetPrintFormattingStatus(f,false);
  PrintTo(f,"return ",List(res,r->[r.family,r.top,Size(r.group),
    List(GeneratorsOfGroup(r.group),a->ListPerm(a,51))]),";\n");CloseStream(f);
end)();
Print("DONE\n");
QUIT;
