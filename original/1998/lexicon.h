/* BR commented out redundant #include files already in immanc.h */
/* #include <stdio.h>
   #include <stdlib.h>
   #include <string.h> */

					/* Lexicons */
/* A binary tree in which strings are ordered alphabetically 
	and indexed chronologically */
struct LexEntry
{
	char *text;
	int index;
	struct LexEntry *left, *right;
};

struct Lexicon
{
	int activeCount, totalCount;
	struct LexEntry *head;
};

struct Lexicon *initLexicon();
void freeLexicon(struct Lexicon *lexicon);
int findLexWord(struct Lexicon *lexicon, char *word);
int getLexWord(struct Lexicon *lexicon, char *word);
void removeLexWord(struct Lexicon *lexicon, char *word);
char *lexWord(struct Lexicon *lexicon, int n);
void printLexicon(struct Lexicon *lexicon);
void writeLexicon(struct Lexicon *lexicon, char *filename);
int caseInsensitiveCompare(void *arg1, void *arg2);
char **listLexicon(struct Lexicon *lexicon);
int totalWords(struct Lexicon *lexicon);
int activeWords(struct Lexicon *lexicon);

