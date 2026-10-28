#pragma once
//==== nucleic-acid (DNA/RNA) support for Complex_Tool ====//__2026_10_21__//
/*
   The original Complex_Tool assumed every chain is a polypeptide:
     - PDB_To_XYZ_AMI_CLE only records a residue when it sees a " CA " atom,
       so nucleic chains (no CA) were silently dropped;
     - the contact code used CB (side-chain) / CA, which do not exist in
       nucleotides, and Recon_Beta_21 would build a fake CB.

   This module supplies the missing pieces:
     1. residue/chain typing (protein / DNA / RNA) from residue names plus an
        atom-signature fallback that covers modified nucleotides;
     2. a standalone reader that builds nucleic chains directly from
        ATOM/HETATM records (P, C1', ... all heavy atoms), independent of the
        protein reader.
*/
#include <string>
#include <vector>
#include "XYZ.h"
#include "Mol_Type.h"
using namespace std;

//---- one heavy atom of a nucleotide residue ----//
struct Nuc_Atom
{
	string name;   // trimmed PDB atom name, e.g. "P", "O5'", "C1'", "N9"
	XYZ xyz;
};

//---- one nucleotide residue ----//
struct Nuc_Residue
{
	string res_name;      // trimmed 3-char residue name, e.g. "DA", "A", "5MC"
	string pdb_number;    // exactly 6 chars: chain + 4-char resseq + insertion
	int res_seq;          // residue sequence number from the ATOM record
	char ins_code;        // insertion code
	vector <Nuc_Atom> atoms;  // heavy atoms only (hydrogens removed)
};

//---- one nucleic chain ----//
struct Nuc_Chain
{
	char chain_id;
	vector <Nuc_Residue> residues;
};

//---- residue typing ----//
// name-table based: MOL_TYPE_DNA / MOL_TYPE_RNA / MOL_TYPE_UNKNOWN(-1)
int Nuc_Residue_Name_Type(const string &res_name);
// atom-signature based: motif "C1' + (P or O4')" identifies a nucleotide,
// presence of O2' then tells RNA from DNA. Works for modified residues.
int Nuc_Residue_Atom_Type(const vector <string> &atom_names);
// combined: atom signature first (authoritative), then the name table
int Nuc_Residue_Type(const string &res_name, const vector <string> &atom_names);
// chain-level type from per-residue counts
int Nuc_Chain_Type(const vector <int> &residue_types);
// "protein" / "dna" / "rna"
const char *Mol_Type_Name(int mol_type);

//---- reader ----//
// Read all nucleic chains from the FIRST model of a PDB file.
// chain_order returns the first-appearance order of every chain
// (ATOM/HETATM), so that the final contact output keeps the file order.
// return: number of nucleic chains kept, or -1 if the file cannot be opened.
int Read_Nucleic_Chains(const string &file,
	vector <Nuc_Chain> &chains, vector <char> &chain_order);
//==== nucleic-acid support ====//over
