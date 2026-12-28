| pair (x initiates with y) | original strands | plan | compiled strands (A / B) | compiled runs as planned in smol-react | rounds to a fixed point |
|---|---|---|---|---|---|
| selfrep_a: A with A | `$=?>$VB^BC$=?>$B%O` / `$=?>$VB^BC$=?>$B%O` | selfrep-a-aa: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| selfrep_b: A with A | `^=?==?>UTBJC^BQ$=?A>^$BB%O` / `^=?==?>UTBJC^BQ$=?A>^$BB%O` | selfrep-b-aa: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| selfrep_c: A with A | `=^=?>DD?M=BP^B$=?>$LU%}Y` / `=^=?>DD?M=BP^B$=?>$LU%}Y` | selfrep-c-aa: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| repl2_a: A with B | `$=?>$VB^BC$=?>$B%O` / `$=K>$VA^BC` | repl2-a-ab: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| repl2_a: B with A | `$=K>$VA^BC` / `$=?>$VB^BC$=?>$B%O` | no: the reaction does not end normally (ran out of steps, after 20000 steps) (ran out of steps after 20000 steps in smol-react too) | | | |
| repl2_a: B with B | `$=K>$VA^BC` / `$=K>$VA^BC` | no: the reaction does not end normally (ran out of steps, after 20000 steps) (ran out of steps after 20000 steps in smol-react too) | | | |
| repl2_b: A with B | `=^=?>DD?M=BP^B$=?>$LU%}Y` / `=^=?>DD?M=BP^B` | repl2-b-ab: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| repl2_b: B with A | `=^=?>DD?M=BP^B` / `=^=?>DD?M=BP^B$=?>$LU%}Y` | repl2-b-ba: copy onto itself, lowered | `EEFFEEFF}LML` / `RRSSRRSSMLM` | yes | 1 |
| repl2_b: B with B | `=^=?>DD?M=BP^B` / `=^=?>DD?M=BP^B` | repl2-b-bb: copy onto itself, lowered | `EEEEEERRRRRR}LML` / `EEEEEERRRRRR}LML` | yes | 1 |
| repl2_c: A with A | `$=?>$U^ANO$=?>$A^BA$=?>$$BU%O` / `$=?>$U^ANO$=?>$A^BA$=?>$$BU%O` | repl2-c-aa: copy onto itself, lowered | `EEEEEERRRRRR$TUV%}LMLGHIMLMLLLMMM` / `EEEEEERRRRRR$TUV%}LMLGHIMLMLLLMMM` | yes | 2 |
| repl2_c: A with B | `$=?>$U^ANO$=?>$A^BA$=?>$$BU%O` / `$=?>$A^BA$=?>$$BU%O` | repl2-c-ab: copy onto itself, lowered | `EEFFEEFF$TUV%}LMLGHIMLMLLLMMM` / `RRSSRRSSLML` | yes | 2 |
| repl2_c: B with A | `$=?>$A^BA$=?>$$BU%O` / `$=?>$U^ANO$=?>$A^BA$=?>$$BU%O` | repl2-c-ba: copy onto itself, lowered; partner executes | `EEFFEEFF$TUV%}LMLGHIMLMLLLMMM` / `RRSSRRSSLML` | yes | 2 |
| repl2_c: B with B | `$=?>$A^BA$=?>$$BU%O` / `$=?>$A^BA$=?>$$BU%O` | repl2-c-bb: copy onto itself, lowered | `EEEEEERRRRRR}LMLMLMLLL` / `EEEEEERRRRRR}LMLMLMLLL` | yes | 2 |
| repl1_a: A with A | `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` / `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` | repl1-a-aa: optimised; partner executes | `EEEEEELMLMLMGHIRRRRRR^D$TUV%>C$=?>A}LLLMMM` / `EEEEEELMLMLMGHIRRRRRR^D$TUV%>C$=?>A}LLLMMM` | yes | 2 |
| repl1_a: A with B | `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` / `$RO` | repl1-a-ab: optimised | `EEFFEEFF^D$TUV>C$=?>A^D%}LMLMLMLLLMMM` / `RRSSRRSSLMLGHI` | yes | 2 |
| repl1_a: B with A | `$RO` / `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` | repl1-a-ba: optimised | `EEFFEEFF}LML` / `RRSSRRSSMLM` | yes | 1 |
| repl1_a: B with B | `$RO` / `$RO` | repl1-a-bb: optimised | `EEEEEERRRRRR}LML` / `EEEEEERRRRRR}LML` | yes | 1 |
| repl1_b: A with A | `HHHR?UYFWJJJRJUUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYHU` / `HHHR?UYFWJJJRJUUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYHU` | repl1-b-aa: optimised; partner executes | `EEEEEELMLMLMRRRRRR^B$TUV>C=========^B^D$TUV>C$=?>A^D%}LLLGHIMMM` / `EEEEEELMLMLMRRRRRR^B$TUV>C=========^B^D$TUV>C$=?>A^D%}LLLGHIMMM` | yes | 1 |
| repl1_b: A with B | `HHHR?UYFWJJJRJUUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYHU` / `UUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYH` | repl1-b-ab: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLGHIMLM` / `RRSSRRSSLLLMMMGHJ` | yes | 1 |
| repl1_b: B with A | `UUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYH` / `HHHR?UYFWJJJRJUUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYHU` | repl1-b-ba: optimised; partner executes | `EEFFEEFF}LMLMLM` / `RRSSRRSSLLL` | yes | 2 |
| repl1_b: B with B | `UUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYH` / `UUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYH` | repl1-b-bb: optimised; partner executes | `EEEEEERRRRRR}LMLMLM` / `EEEEEERRRRRR}LMLMLM` | yes | 2 |
| repl1_c: A with A | `U?IRVOHJVO^$B%>C$=?Q>` / `U?IRVOHJVO^$B%>C$=?Q>` | repl1-c-aa: as traced; partner executes | `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` / `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` | yes | 1 |
| repl1_c: A with B | `U?IRVOHJVO^$B%>C$=?Q>` / `HJVOU?IRVOHJVO^$B%>C$=?Q>` | repl1-c-ab: as traced | `EEFFEEFF^D$TUV%>C$=?>A}LML` / `RRSSRRSSMLMGHILLL` | yes | 1 |
| repl1_c: B with A | `HJVOU?IRVOHJVO^$B%>C$=?Q>` / `U?IRVOHJVO^$B%>C$=?Q>` | repl1-c-ba: as traced; partner executes | `LMLEEFFEEFF^D$TUV%>C$=?>A}MLM` / `RRSSRRSSLLLGHIMMM` | yes | 1 |
| repl1_c: B with B | `HJVOU?IRVOHJVO^$B%>C$=?Q>` / `HJVOU?IRVOHJVO^$B%>C$=?Q>` | repl1-c-bb: as traced | `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` / `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` | yes | 1 |
| jumper1_a: A with A | `$=?DDBB%O` / `$=?DDBB%O` | jumper1-a-aa: copy onto itself, lowered | `EEEEEERRRRRR$L%}LMLMLM` / `EEEEEERRRRRR$L%}LMLMLM` | yes | 2 |
| jumper1_b: A with A | `%$=?>$U^^ZBC>B^C$=?>D$LUOI%OY` / `%$=?>$U^^ZBC>B^C$=?>D$LUOI%OY` | jumper1-b-aa: as traced | `????????%}LML` / `????????%}LML` | yes | 1 |
| jumper1_b: A with B | `%$=?>$U^^ZBC>B^C$=?>D$LUOI%OY` / `%$=?>$U^^ZCC>B^C$=?>D$LUOI%OY` | jumper1-b-ab: as traced | `EEFFEEFF%}LML` / `RRSSRRSSMLM` | yes | 1 |
| jumper1_b: B with A | `%$=?>$U^^ZCC>B^C$=?>D$LUOI%OY` / `%$=?>$U^^ZBC>B^C$=?>D$LUOI%OY` | jumper1-b-ba: as traced | `EEFFEEFF%}LML` / `RRSSRRSSMLM` | yes | 1 |
| jumper1_b: B with B | `%$=?>$U^^ZCC>B^C$=?>D$LUOI%OY` / `%$=?>$U^^ZCC>B^C$=?>D$LUOI%OY` | jumper1-b-bb: as traced | `????????%}LML` / `????????%}LML` | yes | 1 |
| jumper2_a: A with A | `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` / `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` | jumper2-a-aa: optimised | `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJMMM` / `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJMMM` | yes | 2 |
| jumper2_a: A with B | `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` / `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` | jumper2-a-ab: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLMLMLLLGHIMMM` / `RRSSRRSSLMLMLMLLLGHJ` | yes | 2 |
| jumper2_a: B with A | `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` / `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` | jumper2-a-ba: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLMLMLLLGHI` / `RRSSRRSSMMMLMLMLMGHJLLL` | yes | 2 |
| jumper2_a: B with B | `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` / `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` | jumper2-a-bb: optimised | `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJ` / `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJ` | yes | 2 |
| mutual_a: A with B | `$=?>$VB^BC$=?>$B%O` / `$=?>D^ZC$=?R$VA^BC$=?F>$B%O` | mutual-a-ab: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| mutual_a: B with A | `$=?>D^ZC$=?R$VA^BC$=?F>$B%O` / `$=?>$VB^BC$=?>$B%O` | mutual-a-ba: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `RRSSRRSSLLL` | yes | 2 |
| mutual_a: B with B | `$=?>D^ZC$=?R$VA^BC$=?F>$B%O` / `$=?>D^ZC$=?R$VA^BC$=?F>$B%O` | mutual-a-bb: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLMLMGHI` | yes | 2 |
| mutual_b: A with A | `^=?>UDN=?>UNTBBJ^B$=?L>^$B%TBG%O` / `^=?>UDN=?>UNTBBJ^B$=?L>^$B%TBG%O` | mutual-b-aa: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| mutual_b: A with B | `^=?>UDN=?>UNTBBJ^B$=?L>^$B%TBG%O` / `^=?==?>VM$B^B$=?K>^$BTB%O` | mutual-b-ab: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| mutual_b: B with A | `^=?==?>VM$B^B$=?K>^$BTB%O` / `^=?>UDN=?>UNTBBJ^B$=?L>^$B%TBG%O` | mutual-b-ba: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| mutual_b: B with B | `^=?==?>VM$B^B$=?K>^$BTB%O` / `^=?==?>VM$B^B$=?K>^$BTB%O` | mutual-b-bb: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| hyper_a: A with A | `$RO$EB^$B%>C$==?>GCQDO` / `$RO$EB^$B%>C$==?>GCQDO` | hyper-a-aa: optimised; partner executes | `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` / `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` | yes | 1 |
| hyper_a: A with B | `$RO$EB^$B%>C$==?>GCQDO` / `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` | hyper-a-ab: optimised | `EEFFEEFF^D$TUV%>C$=?>A}LMLMLMLLL` / `RRSSRRSSMMMGHILML` | yes | 2 |
| hyper_a: B with A | `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` / `$RO$EB^$B%>C$==?>GCQDO` | hyper-a-ba: optimised | `EEFFEEFF^D$TUV%>C$=?>A^D%}LMLMLMLLLMMM` / `RRSSRRSSLMLGHIMLM` | yes | 2 |
| para2_b: R with R | `$=?>=$OBO^B$=?>$BLU%}GYH` / `$=?>=$OBO^B$=?>$BLU%}GYH` | para2-b-rr: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLMLMGHI` | yes | 2 |
| para2_b: R with P | `$=?>=$OBO^B$=?>$BLU%}GYH` / `$=?>=$O` | para2-b-rp: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `RRSSRRSSLLL` | yes | 2 |
| para2_b: P with R | `$=?>=$O` / `$=?>=$OBO^B$=?>$BLU%}GYH` | para2-b-pr: copy onto itself, lowered | `EEFFEEFF}LML` / `RRSSRRSSMLM` | yes | 1 |
| para2_b: P with P | `$=?>=$O` / `$=?>=$O` | para2-b-pp: copy onto itself, lowered | `EEEEEERRRRRR}LML` / `EEEEEERRRRRR}LML` | yes | 1 |
| para2_c: R with P | `$=?>$A^BA$=?>$$BU%O` / `$=?$U^^AO` | para2-c-rp: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `RRSSRRSSLLL` | yes | 2 |
| para2_c: P with R | `$=?$U^^AO` / `$=?>$A^BA$=?>$$BU%O` | para2-c-pr: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A}LMLGHI` / `RRSSRRSSMLMLLL` | yes | 2 |
| para2_c: P with P | `$=?$U^^AO` / `$=?$U^^AO` | para2-c-pp: copy onto itself, lowered | `EEEEEERRRRRR}LMLMLM` / `EEEEEERRRRRR}LMLMLM` | yes | 2 |
| para12_a: R with R | `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` / `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` | para12-a-rr: optimised | `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJ` / `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJ` | yes | 2 |
| para12_a: R with P | `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` / `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` | para12-a-rp: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLMLMLLLGHI` / `RRSSRRSSMMMLMLMLMGHJLLL` | yes | 2 |
| para12_a: P with R | `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` / `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` | para12-a-pr: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLMLMLLLGHIMMM` / `RRSSRRSSLMLMLMLLLGHJ` | yes | 2 |
| para12_a: P with P | `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` / `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` | para12-a-pp: optimised | `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJMMM` / `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJMMM` | yes | 2 |
