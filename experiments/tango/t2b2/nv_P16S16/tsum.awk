# compact a smol-react --steptrace: control ops, side changes, copy-loop first/last, the end
/^T / { st=$2; op=$3; sides=$4$6$8$10;
  if (op=="=" ) { if (!inloop) { inloop=1; first=$0; n=0 } n++; last=$0; prev=sides; next }
  if (inloop && op!="?" && op!=">" ) { print "  [copy loop: " n " '=' ; first: " substr(first,3) " ; last: " substr(last,3) "]"; inloop=0 }
  if (inloop) next
  if (op ~ /[$%^>}]/ || sides!=prev) print substr($0,3)
  prev=sides; next }
/^(PROD|END|PAIR)/ { if (inloop) { print "  [copy loop: " n " '=' ; last: " substr(last,3) "]"; inloop=0 } ; print substr($0,1,200) }
