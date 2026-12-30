g++ -O3 -march=native -o evx evx.cpp ; g++ -O3 -march=native -o evm evm.cpp ; g++ -O3 -march=native -o ev ev.cpp   (bb.h : programme lineaire dual + separation et evaluation)
Arguments : graine, sommets max, secondes, aretes max, noeuds max, profils max, taille du reservoir, seuil, relance(s), mode (0 general, 1 multicast, 2 broadcast)
broadcast_4 : ./evm 1 4 40 6 5000 4000 40 1.2 10 2        -> 1.4856846 (limite 52/35)
multicast_7 : ./evx 62 7 100 14 1000 8000 200 1.4 1e9 1   -> 1.5325653 (limite 141/92)
general_run71 : ./evx 71 7 1500 14 2000 8000 300 1.5 1e9 0
general_run72 : ./evx 72 8 1500 15 1500 12000 300 1.52 1e9 0
general_run73 : ./evx 73 6 1500 14 3000 8000 300 1.4 700 0
general_7_short : ./evx 64 7 100 14 1000 8000 300 1.5 1e9 0
general_9_partial : ./ev 33 9 420 15 600 10000 100 1.56 (version anterieure, interrompue)
Recherches heuristiques en flottants, limitees en temps : la trajectoire depend de la machine. Seul verify.py prouve.
