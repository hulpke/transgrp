Census49Raw:=ReadAsFunction("data/transitive_degree49.g")();;
Census49:=List(Census49Raw,gs->Group(List(gs,PermList)));;
Assert(0,Length(Census49)=545);
Census49Group:=function(i)
  if not IsInt(i) or i<1 or i>Length(Census49) then Error("index must be in [1..545]"); fi;
  return Census49[i];
end;;
Print("Loaded ",Length(Census49)," groups of degree 49. Use Census49Group(i).\n");
