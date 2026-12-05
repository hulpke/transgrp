# Writes the TransGrp data files for degrees 49, 50, 51 with Hulpke's
# PrintTransGrps (file splittrans of the TransGrp repository).
# Order: by group order, ties by the index of the construction.
LoadPackage("transgrp");;
Read("splittrans");;
(function()
local deg,recs,f,n,grps,props,i,g,min,open,out,owner,over,o,r;
  # minimality decided separately for the groups the fast tests left open:
  # [degree, construction index, minimal?]
  over:=ReadAsFunction("open_cases_result.g")();
  owner:=rec(49:="2026, Stefanos Aivazidis",50:="2026, Stefanos Aivazidis",
             51:="2026, Benjamin Sambale");
  for deg in [49,50,51] do
    recs:=[];
    for f in Filtered(DirectoryContents("out"),
          x->EndsWith(x,Concatenation("_",String(deg),".g"))) do
      Append(recs,ReadAsFunction(Concatenation("out/",f))());
    od;
    n:=Length(recs);
    for o in Filtered(over,o->o[1]=deg) do
      r:=First(recs,r->r[1]=o[2]);
      Assert(0,r[3]="open");r[3]:=o[3];
    od;
    Assert(0,SortedList(List(recs,r->r[1]))=[1..n]);
    SortBy(recs,r->[r[2][1],r[1]]);
    grps:=List(recs,r->List(r[4],PermList));
    props:=List(recs,r->r[2]);
    for i in [1..n] do
      g:=Group(grps[i]);
      Assert(0,Size(g)=props[i][1] and IsTransitive(g,[1..deg]));
    od;
    COPYRIGHT:=Concatenation(owner.(deg),"\n");
    PrintTransGrps(deg,grps,props);
    min:=Filtered([1..n],i->recs[i][3]=true);
    open:=Filtered([1..n],i->recs[i][3]="open");
    out:=OutputTextFile(Concatenation("minimal",String(deg),".g"),false);
    SetPrintFormattingStatus(out,false);
    AppendTo(out,"return [",min,",",open,"];\n");CloseStream(out);
    out:=OutputTextFile(Concatenation("index",String(deg),".csv"),false);
    SetPrintFormattingStatus(out,false);
    AppendTo(out,"transgrp_index,construction_index,order\n");
    for i in [1..n] do AppendTo(out,i,",",recs[i][1],",",props[i][1],"\n");od;
    CloseStream(out);
    Print("degree ",deg,": ",n," groups, minimal ",Length(min),", open ",open,"\n");
  od;
end)();
QUIT;
