# Second construction of the transitive groups of degree 49 from a block
# system of seven blocks of size 7, with the degree-50 routines instead of the
# Dobson-Witte classification. Groups with a unique block system arise once;
# the others are reduced by conjugacy in S_49. Gives the count 545.
# Run from a degree-50 calculation directory (output/transitive50/ present).
Read("output/transitive50/load_all.g");;
claude_Diag:=function(T,hi)
  # local socle T with N_{S_7}(T)=T: the groups T^7.H and diag(T) x H
  local h,full,diag;
  h:=TransitiveGroup(7,hi);
  full:=Group(Concatenation(Concatenation(List([1..7],i->List(GeneratorsOfGroup(T),
          a->T50SingleLocal(7,7,i,a)))),List(GeneratorsOfGroup(h),a->T50Lift(7,7,a))));
  diag:=Group(Concatenation(List(GeneratorsOfGroup(T),a->T50StripLocal(7,7,[1..7],a)),
          List(GeneratorsOfGroup(h),a->T50Lift(7,7,a))));
  return [full,diag];
end;;
(function()
local new,hi,l,g,multi,single,reps,t,S;
  t:=Runtime();new:=[];
  for hi in [1..7] do
    l:=T50Affine(7,7,hi,"check49data",[]);Print("affine top ",hi,": ",Length(l),"\n");
    Append(new,l);
    l:=T50SimpleCase(7,7,6,hi,"check49data",[]);Print("A7 top ",hi,": ",Length(l),"\n");
    Append(new,l);
    l:=claude_Diag(Socle(PrimitiveGroup(7,5)),hi);Append(new,l);
  od;
  Print("raw imprimitive: ",Length(new)," ms=",Runtime()-t,"\n");
  for g in new do Assert(1,IsTransitive(g,[1..49]));od;
  multi:=Filtered(new,g->Length(AllBlocks(g))>1);single:=Filtered(new,g->Length(AllBlocks(g))=1);
  Print("one block system: ",Length(single),", several: ",Length(multi),"\n");
  S:=SymmetricGroup(49);reps:=[];
  for g in multi do
    if ForAll(reps,r->Size(r)<>Size(g) or not IsConjugate(S,r,g)) then Add(reps,g);fi;
  od;
  Print("several, up to conjugacy: ",Length(reps),"\n");
  new:=Concatenation(single,reps,List([1..NrPrimitiveGroups(49)],i->PrimitiveGroup(49,i)));
  Print("DEGREE 49 TOTAL ",Length(new)," ms=",Runtime()-t,"\n");
end)();
