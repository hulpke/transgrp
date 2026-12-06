Read("census_common.g");;
LoadReps:=function(path)
  return List(ReadAsFunction(path)(),gs->Group(List(gs,PermList)));
end;;
tot:=0;;
for hi in [1..7] do
  p:=7;; h:=TransitiveGroup(7,hi);; nh:=Normalizer(SymmetricGroup(7),h);;
  r2:=LoadReps(Concatenation("data/quotient_q2_h",String(hi),".g"));;
  r3:=LoadReps(Concatenation("data/quotient_q3_h",String(hi),".g"));;
  r6:=LoadReps(Concatenation("data/quotient_p7_m6_h",String(hi),".g"));;
  z2:=T49BaseCycles(7,2);; z3:=T49BaseCycles(7,3);; z6:=T49BaseCycles(7,6);;
  tg:=GeneratorsOfGroup(h);;
  gens6:=Concatenation(z6,List(tg,a->T49BlockLift(7,6,a)));;
  w6:=Group(gens6);;
  w2:=Group(Concatenation(z2,List(tg,a->T49BlockLift(7,2,a))));;
  w3:=Group(Concatenation(z3,List(tg,a->T49BlockLift(7,3,a))));;
  nw3:=Group(Concatenation(z3,List(GeneratorsOfGroup(nh),a->T49BlockLift(7,3,a))));;
  nw6:=Group(Concatenation(z6,List(GeneratorsOfGroup(nh),a->T49BlockLift(7,6,a))));;
  f2:=GroupHomomorphismByImages(w6,w2,gens6,Concatenation(z2,List(tg,a->T49BlockLift(7,2,a))));;
  f3:=GroupHomomorphismByImages(w6,w3,gens6,Concatenation(z3,List(tg,a->T49BlockLift(7,3,a))));;
  blocks3:=List([0..6],i->[3*i+1..3*i+3]);;
  for b in r3 do
    nr:=Normalizer(nw3,b);;
    Assert(1,Size(Action(nr,blocks3,OnSets))=Size(nh));
  od;
  productreps:=[];;
  for a in r2 do
    for b in r3 do
      g:=Intersection(PreImage(f2,a),PreImage(f3,b));;
      Assert(1,Size(g)=Size(a)*Size(b)/Size(h));
      Add(productreps,g);;
    od;
  od;
  hits:=[];;
  for g in productreps do
    matches:=[];;
    for j in [1..Length(r6)] do
      if Size(g)=Size(r6[j]) and IsConjugate(nw6,g,r6[j]) then Add(matches,j); fi;
    od;
    Assert(1,Length(matches)=1); Add(hits,matches[1]);
  od;
  Assert(1,Length(hits)=Length(r6) and Set(hits)=[1..Length(r6)]);
  tot:=tot+Length(hits);;
  Print("PRODUCT CHECK H=",hi," binary=",Length(r2)," ternary=",Length(r3),
    " mixed=",Length(r6)," bijective=true\n");
od;
Print("PRODUCT CHECK total=",tot,"\n");
QUIT;
