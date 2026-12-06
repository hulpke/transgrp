P4:=5;; OUT:="out20";; Read("run4p.g");;
ids:=List(all,g->TransitiveIdentification(g));;
Print("library ",NrTransitiveGroups(20)," constructed ",Length(ids)," distinct ids ",Length(Set(ids)),
  " missing ",Difference([1..NrTransitiveGroups(20)],ids)," duplicates ",
  Filtered(Collected(ids),x->x[2]>1),"\n");
QUIT;
