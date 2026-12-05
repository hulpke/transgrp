Read("threep.g");
(function()
local p,res,ids,t,n;
  for p in [5,7,11,13] do
    t:=Runtime();n:=3*p;res:=T3PAll(p);
    Print("degree ",n,": constructed ",Length(res)," library ",NrTransitiveGroups(n)," ms=",Runtime()-t,"\n");
    ids:=List(res,r->TransitiveIdentification(r.group));
    Print("degree ",n,": distinct ids ",Length(Set(ids)),", bijection ",
      SortedList(ids)=[1..NrTransitiveGroups(n)]," ms=",Runtime()-t,"\n");
  od;
end)();
Print("DONE\n");
QUIT;
