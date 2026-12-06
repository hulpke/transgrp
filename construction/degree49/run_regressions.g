Read("census_common.g");;
for p in [3,5] do
  c:=T49Census(p,"data");;
  matches:=T49CompareCatalogue(p,c.groups);;
  PrintTo(Concatenation("data/catalogue_matches_degree",String(p^2),".g"),"return ",matches,";\n");
od;
QUIT;
