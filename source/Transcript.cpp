#include "Transcript.h"
#include <cstring>

Transcript::Transcript()
{
    reset();
};

//Copies the trivially-copyable members and STL members exactly as the compiler-generated
//copy would, EXCEPT the per-exon arrays (exons/shiftSJ/canonSJ/sjAnnot/sjStr) are copied only
//for the used rows [0,nExons). Those tail rows are never read before being (re)written when an
//exon is added (see stitchAlignToTranscript), and no code iterates the arrays past nExons (only
//bounds checks reference MAX_N_EXONS), so skipping them is behavior-preserving. All scalars are
//copied via a single block memcpy so no member can be accidentally omitted, and this is correct
//for every run mode. Motivation: the recursion in stitchWindowAligns is dominated by Transcript
//copies of objects whose nExons is typically 1-4, while the arrays are sized for MAX_N_EXONS.
void Transcript::copyPODused(const Transcript & t)
{
    uint n=t.nExons;
    std::memcpy(exons,   t.exons,   n*sizeof(exons[0]));
    std::memcpy(shiftSJ, t.shiftSJ, n*sizeof(shiftSJ[0]));
    std::memcpy(canonSJ, t.canonSJ, n*sizeof(canonSJ[0]));
    std::memcpy(sjAnnot, t.sjAnnot, n*sizeof(sjAnnot[0]));
    std::memcpy(sjStr,   t.sjStr,   n*sizeof(sjStr[0]));
    //one contiguous block of all scalar/pointer members: [intronMotifs .. varInd)
    char *dBeg = reinterpret_cast<char*>(&intronMotifs);
    char *dEnd = reinterpret_cast<char*>(&varInd);
    std::memcpy(dBeg, reinterpret_cast<const char*>(&t.intronMotifs), dEnd-dBeg);
}

Transcript::Transcript(const Transcript & t)
    : cigar(t.cigar), varInd(t.varInd), varGenCoord(t.varGenCoord),
      varReadCoord(t.varReadCoord), varAllele(t.varAllele), alignGenes(t.alignGenes)
{
    copyPODused(t);
}

Transcript & Transcript::operator=(const Transcript & t)
{
    if (this!=&t) {
        cigar=t.cigar; varInd=t.varInd; varGenCoord=t.varGenCoord;
        varReadCoord=t.varReadCoord; varAllele=t.varAllele; alignGenes=t.alignGenes;
        copyPODused(t);
    }
    return *this;
}

void Transcript::reset() {
    extendL=0;

//     for (uint ii=0;ii<4;ii++) {
//         polyXlength[ii]=0;
//         polyXnMM[ii]=0;
//     };
    primaryFlag=false;

    rStart=0; roStart=0; rLength=0; gStart=0; gLength=0; //read and genomic coordinates

    maxScore=0;
    nMatch=0;
    nMM=0;

    nGap=0; lGap=0; lDel=0; lIns=0; nDel=0; nIns=0;

    nUnique=nAnchor=0;
};

void Transcript::add(Transcript *trIn) {
    maxScore+=trIn->maxScore;
    nMatch+=trIn->nMatch;
    nMM+=trIn->nMM;
    nGap+=trIn->nGap; lGap+=trIn->lGap;
    lDel+=trIn->lDel; nDel+=trIn->nDel;
    lIns+=trIn->lIns; nIns+=trIn->nIns;
    nUnique+=trIn->nUnique;
};

void Transcript::extractSpliceJunctions(vector<array<uint64,2>> &sjOut, bool &annotYes)
{
    annotYes=true;
    for (uint64 iex=0; iex<nExons-1; iex++) {//record all junctions
        if (canonSJ[iex]>=0) {//only record junctions, not indels or mate gap
            array<uint64,2> sj;
            sj[0]=exons[iex][EX_G]+exons[iex][EX_L];//start
            sj[1]=exons[iex+1][EX_G] - sj[0]; //gap
            sjOut.push_back(sj);
            if (sjAnnot[iex]==0)
                annotYes=false;//if one of the SJs is unannoated, annotYes=false
        };
    };
};

uint64 Transcript::chrStartLengthExtended()
{
    uint64 start1  = cStart - exons[0][EX_R];
    uint64 length1 = exons[nExons-1][EX_G] + Lread - exons[nExons-1][EX_R] - exons[0][EX_G] + exons[0][EX_R];
    
    return (start1 << 32) | length1;
};
