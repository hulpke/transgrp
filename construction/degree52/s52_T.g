# Family T: two blocks of size 26, kernel actions L in LS (only L without
# blocks of size 2 are needed).  usage: LS:=[...];; Read("s52_T.g");
Read("d52lib.g");;
for hi in LS do
  if not IsExistingFile(Concatenation(OUT,"/two_blocks_n26_l",String(hi),".g")) then
    T50TwoBlocks(26,hi,OUT);
  fi;
od;
Print("T DONE\n");
QUIT;
