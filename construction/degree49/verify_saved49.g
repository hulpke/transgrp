Read("census_common.g");;
Read("verify49.g");;
all49:=T49Load("data/transitive_degree49.g");;
Assert(1,Length(all49)=545);
T49Verify(all49{[1..40]},all49{[41..184]},all49{[185..226]},
  all49{[227..270]},all49{[271..545]},"data");;
QUIT;
