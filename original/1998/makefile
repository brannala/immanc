immanc4: nrutil.o sort.o lexicon.o immanc4.o ran1.o
	gcc nrutil.o sort.o lexicon.o immanc4.o ran1.o -o immanc4 -lm
nrutil.o: nrutil.c
	gcc -c nrutil.c
sort.o: nrutil.h sort.c
	gcc -c sort.c
lexicon.o: lexicon.h lexicon.c
	gcc -c lexicon.c
immanc4.o: immanc4.c
	gcc -c immanc4.c
ran1.o: ran1.c
	gcc -c ran1.c

