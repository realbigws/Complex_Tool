#pragma once
#include "Backbone_Sidechain.h"
#include "Mol_Type.h"
#include <string>
#include <vector>
using namespace std;

 //====class_PDB_Residue====// 
class PDB_Residue 
{
public:
	PDB_Residue(void);
	~PDB_Residue(void);
	PDB_Residue(const PDB_Residue & pdb_residue);
	PDB_Residue & operator =(const PDB_Residue & pdb_residue);

//======== variables ========//
private:
	char AA_residue;               //aminoacid type 'A->Z'
	string PDB_residue_number;     //number in PDB_Residue, exactly 6 chars
	Backbone_Sidechain backbone;   //backbone (N,CA,C,O)
	Backbone_Sidechain sidechain;  //sidechain (maximal sidechain is 10 for W)

public:
	vector <XYZ> hydro_rec;        //hydrogen record

	//---- nucleic-acid support ----//__2026_10_21__//
	//-> for a nucleotide residue, the amino-acid backbone/sidechain slots are
	//   unused; the complete heavy-atom list is stored here (P, O5', C5', C4',
	//   O4', C3', O3', C2', C1', base atoms, ...). mol_type stays
	//   MOL_TYPE_PROTEIN (0) for every residue produced by the protein reader,
	//   so protein behavior is unchanged.
	int mol_type;                       //MOL_TYPE_PROTEIN / DNA / RNA
	vector <string> heavy_atom_name;    //trimmed atom name, e.g. "C1'"
	vector <XYZ>    heavy_atom_xyz;     //heavy-atom coordinates

//======== functions ========//
public:
	//init 
	int PDB_residue_backbone_initialize(char c);
	int PDB_residue_sidechain_initialize(char c);
	//check 
	int PDB_residue_backbone_check(int check = 4); //[N,CA,C,O](backbone)
	int PDB_residue_sidechain_check(void);
	int PDB_residue_CB_check(void);

	//[backbone] (set & get)
	//(atom_name mode)
	int set_backbone_atom( const string &atom_name, const XYZ &atom, int numb = 0, double R = 1.0, double tmpr = 20.0 );
	int get_backbone_atom( const string &atom_name, XYZ &atom, int & numb, double & R, double & tmpr ) const;
	int get_backbone_atom( const string &atom_name, XYZ &atom ) const;
	int get_backbone_atom( const string &atom_name, int &numb ) const;
	//(index mode)
	int set_backbone_atom( int index, const XYZ &atom, int numb = 0, double R = 1.0, double tmpr = 20.0 );
	int get_backbone_atom( int index, XYZ &atom, int & numb, double & R, double & tmpr ) const;
	int get_backbone_atom( int index, XYZ &atom ) const;
	int get_backbone_atom( int index, int &numb ) const;
	//[sidechain] (set & get)
	//(atom_name mode)
	int set_sidechain_atom( const string &atom_name, const XYZ &atom, int numb = 0, double R = 1.0, double tmpr = 20.0 );
	int get_sidechain_atom( const string &atom_name, XYZ &atom, int & numb, double & R, double & tmpr ) const;
	int get_sidechain_atom( const string &atom_name, XYZ &atom ) const;
	int get_sidechain_atom( const string &atom_name, int &numb ) const;
	//(index mode)
	int set_sidechain_atom( int index, const XYZ &atom, int numb = 0, double R = 1.0, double tmpr = 20.0 );
	int get_sidechain_atom( int index, XYZ &atom, int & numb, double & R, double & tmpr ) const;
	int get_sidechain_atom( int index, XYZ &atom ) const;
	int get_sidechain_atom( int index, int &numb ) const;

	//[nucleic acid] (set & get)
	int set_mol_type(int type);
	int get_mol_type() const;
	int add_heavy_atom(const string &atom_name, const XYZ &atom);
	int get_heavy_atom(const string &atom_name, XYZ &atom) const;
	int get_heavy_atom_count() const;
	int get_heavy_atoms(vector <XYZ> &atom) const;

	//[set and get] (others)
	int get_backbone_totnum() const;
	int get_sidechain_totnum() const;
	int get_backbone_part_index(int i) const;
	int get_sidechain_part_index(int i) const;
	int set_AA(char c);
	char get_AA() const;
	int set_PDB_residue_number(const string & res_num);
	int get_PDB_residue_number(string &res_num) const;
	
	//-> PDB_Residue to XYZ_array + sidechain_count //__130830__//
	int get_XYZ_array(XYZ *XYZ_array,int &sidechain_count);
};
//====class_PDB_Residue====//over 
