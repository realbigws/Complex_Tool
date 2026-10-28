#include "Nucleic_Support.h"
#include "PDB_Utility.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <ctype.h>
using namespace std;

//============ small helpers ============//
static string Trim_Blank(const string &in)
{
	size_t b=in.find_first_not_of(" \t\r\n");
	if(b==string::npos)return "";
	size_t e=in.find_last_not_of(" \t\r\n");
	return in.substr(b,e-b+1);
}
static string To_Upper(const string &in)
{
	string out=in;
	for(size_t i=0;i<out.size();i++)out[i]=toupper((unsigned char)out[i]);
	return out;
}
//-> hydrogen record? (element column first, atom name as fallback)
static int Is_Hydrogen_Atom(const string &atom_name,const string &element)
{
	string e=To_Upper(Trim_Blank(element));
	if(e=="H"||e=="D")return 1;
	if(e!="")return 0;
	string n=Trim_Blank(atom_name);
	if(n=="")return 0;
	if(n[0]=='H'||n[0]=='D')return 1;
	if(n.size()>1 && isdigit((unsigned char)n[0]) && (n[1]=='H'||n[1]=='D'))return 1;
	return 0;
}

//============ residue name table ============//__2026_10_21__//
//[note]: modified nucleotides are labelled as RNA here; the atom-signature
//        (presence of O2') always overrides this table, so 2'-deoxy
//        modifications are still typed as DNA when they really are.
struct NUC_Name_Entry
{
	const char *name;
	int type;
};
static const NUC_Name_Entry NUC_NAME_TABLE[] =
{
	//--- DNA ---//
	{"DA",MOL_TYPE_DNA},{"DC",MOL_TYPE_DNA},{"DG",MOL_TYPE_DNA},
	{"DT",MOL_TYPE_DNA},{"DU",MOL_TYPE_DNA},{"DI",MOL_TYPE_DNA},
	//--- RNA ---//
	{"A",MOL_TYPE_RNA},{"C",MOL_TYPE_RNA},{"G",MOL_TYPE_RNA},
	{"U",MOL_TYPE_RNA},{"I",MOL_TYPE_RNA},
	{"RA",MOL_TYPE_RNA},{"RC",MOL_TYPE_RNA},{"RG",MOL_TYPE_RNA},{"RU",MOL_TYPE_RNA},
	//--- legacy three-letter forms ---//
	{"ADE",MOL_TYPE_RNA},{"CYT",MOL_TYPE_RNA},{"GUA",MOL_TYPE_RNA},
	{"THY",MOL_TYPE_DNA},{"URI",MOL_TYPE_RNA},{"URA",MOL_TYPE_RNA},
	//--- common modified nucleotides (PSU/5MU/H2U/4SU/...) ---//
	{"PSU",MOL_TYPE_RNA},{"5MU",MOL_TYPE_RNA},{"5MC",MOL_TYPE_RNA},
	{"4SU",MOL_TYPE_RNA},{"H2U",MOL_TYPE_RNA},{"5BU",MOL_TYPE_RNA},
	{"5IU",MOL_TYPE_RNA},{"5FC",MOL_TYPE_RNA},{"5HC",MOL_TYPE_RNA},
	{"4AC",MOL_TYPE_RNA},{"B8H",MOL_TYPE_RNA},{"OMC",MOL_TYPE_RNA},
	{"OMG",MOL_TYPE_RNA},{"OMU",MOL_TYPE_RNA},{"OMA",MOL_TYPE_RNA},
	{"2MG",MOL_TYPE_RNA},{"1MG",MOL_TYPE_RNA},{"7MG",MOL_TYPE_RNA},
	{"M2G",MOL_TYPE_RNA},{"3MG",MOL_TYPE_RNA},{"6MA",MOL_TYPE_RNA},
	{"1MA",MOL_TYPE_RNA},{"2MA",MOL_TYPE_RNA},{"MA6",MOL_TYPE_RNA},
	{"MIA",MOL_TYPE_RNA},{"2AU",MOL_TYPE_RNA},{"4SC",MOL_TYPE_RNA},
	{"4OC",MOL_TYPE_RNA},{"8AN",MOL_TYPE_RNA},{"1SC",MOL_TYPE_RNA},
	{"2SC",MOL_TYPE_RNA},{"5AA",MOL_TYPE_RNA},{"1RN",MOL_TYPE_RNA},
	{"GAO",MOL_TYPE_RNA},{"U8U",MOL_TYPE_RNA},{"QUO",MOL_TYPE_RNA},
	{"CCC",MOL_TYPE_DNA},{"5CM",MOL_TYPE_DNA},{"5HM",MOL_TYPE_DNA},
	{"8OG",MOL_TYPE_DNA},{"6OG",MOL_TYPE_DNA}
};
static const int NUC_NAME_TABLE_SIZE=(int)(sizeof(NUC_NAME_TABLE)/sizeof(NUC_NAME_TABLE[0]));

int Nuc_Residue_Name_Type(const string &res_name)
{
	string key=To_Upper(Trim_Blank(res_name));
	if(key=="")return MOL_TYPE_UNKNOWN;
	for(int i=0;i<NUC_NAME_TABLE_SIZE;i++)
	{
		if(key==NUC_NAME_TABLE[i].name)return NUC_NAME_TABLE[i].type;
	}
	return MOL_TYPE_UNKNOWN;
}

//============ atom-signature typing ============//
//-> a nucleotide always has C1' plus a sugar/phosphate anchor (P or O4').
//   O2' is present in ribose (RNA) and absent in deoxyribose (DNA).
int Nuc_Residue_Atom_Type(const vector <string> &atom_names)
{
	int has_c1=0;
	int has_anchor=0;
	int has_o2=0;
	for(int i=0;i<(int)atom_names.size();i++)
	{
		const string &a=atom_names[i];
		if(a=="C1'")has_c1=1;
		else if(a=="P"||a=="O4'"||a=="C4'")has_anchor=1;
		else if(a=="O2'")has_o2=1;
	}
	if(has_c1==0||has_anchor==0)return MOL_TYPE_UNKNOWN;
	return (has_o2==1)?MOL_TYPE_RNA:MOL_TYPE_DNA;
}
int Nuc_Residue_Type(const string &res_name, const vector <string> &atom_names)
{
	int by_atom=Nuc_Residue_Atom_Type(atom_names);
	if(by_atom!=MOL_TYPE_UNKNOWN)return by_atom;
	return Nuc_Residue_Name_Type(res_name);
}
int Nuc_Chain_Type(const vector <int> &residue_types)
{
	int dna=0,ma=0;
	for(int i=0;i<(int)residue_types.size();i++)
	{
		if(residue_types[i]==MOL_TYPE_DNA)dna++;
		else if(residue_types[i]==MOL_TYPE_RNA)ma++;
	}
	if(dna==0&&ma==0)return MOL_TYPE_UNKNOWN;
	return (dna>=ma)?MOL_TYPE_DNA:MOL_TYPE_RNA;
}
const char *Mol_Type_Name(int mol_type)
{
	if(mol_type==MOL_TYPE_PROTEIN)return "protein";
	if(mol_type==MOL_TYPE_DNA)return "dna";
	if(mol_type==MOL_TYPE_RNA)return "rna";
	return "unknown";
}

//============ nucleic chain reader ============//
int Read_Nucleic_Chains(const string &file,
	vector <Nuc_Chain> &chains, vector <char> &chain_order)
{
	chains.clear();
	chain_order.clear();
	ifstream fin(file.c_str());
	if(fin.fail()!=0)return -1;

	string buf;
	vector <Nuc_Chain> all_chain;         // every chain seen in the file
	vector < vector<int> > all_type;      // parallel: per-residue type
	vector <int> protein_res;             // parallel: #protein residues
	vector <int> chain_slot(256,-1);
	int model=0;
	int total_atom=0;

	for(;;)
	{
		if(!getline(fin,buf,'\n'))break;
		if(!buf.empty() && buf[buf.size()-1]=='\r')buf.erase(buf.size()-1);
		if(buf.size()<6)continue;
		//--- model handling: keep the first model only ---//
		if(buf.compare(0,5,"MODEL")==0)
		{
			model++;
			if(model>1)break;
			continue;
		}
		if(buf.compare(0,6,"ENDMDL")==0)
		{
			if(model>=1)break;
			continue;
		}
		if(buf.compare(0,3,"END")==0)break;
		//--- atom records ---//
		if(buf.compare(0,6,"ATOM  ")!=0 && buf.compare(0,6,"HETATM")!=0)continue;
		if(buf.size()<54)continue;
		total_atom++;

		char chain_id=buf[21];
		string atom_name=Trim_Blank(buf.substr(12,4));
		char alt_loc=buf[16];
		string res_name=Trim_Blank(buf.substr(17,3));
		string res_seq_str=buf.substr(22,4);
		char ins_code=buf[26];
		string element=(buf.size()>=78)?buf.substr(76,2):string("");
		double x=strtod(buf.substr(30,8).c_str(),NULL);
		double y=strtod(buf.substr(38,8).c_str(),NULL);
		double z=strtod(buf.substr(46,8).c_str(),NULL);

		//--- altloc: keep blank / A / 1 ---//
		if(alt_loc!=' '&&alt_loc!='A'&&alt_loc!='1')continue;
		//--- hydrogens are not heavy atoms ---//
		if(Is_Hydrogen_Atom(atom_name,element)==1)continue;
		if(atom_name=="")continue;

		//--- chain slot ---//
		unsigned char uc=(unsigned char)chain_id;
		if(chain_slot[uc]==-1)
		{
			chain_slot[uc]=(int)all_chain.size();
			Nuc_Chain nc;
			nc.chain_id=chain_id;
			all_chain.push_back(nc);
			all_type.push_back(vector <int>());
			protein_res.push_back(0);
			//-> record the first-appearance order of every chain
			int found=0;
			for(int k=0;k<(int)chain_order.size();k++)if(chain_order[k]==chain_id)found=1;
			if(found==0)chain_order.push_back(chain_id);
		}
		int ci=chain_slot[uc];
		Nuc_Chain &nc=all_chain[ci];

		//--- residue boundary ---//
		int new_res=0;
		if(nc.residues.size()==0)new_res=1;
		else
		{
			Nuc_Residue &last=nc.residues.back();
			if(last.res_seq!=atoi(res_seq_str.c_str()) || last.ins_code!=ins_code
				|| last.res_name!=res_name)new_res=1;
		}
		if(new_res==1)
		{
			Nuc_Residue nr;
			nr.res_name=res_name;
			nr.res_seq=atoi(res_seq_str.c_str());
			nr.ins_code=ins_code;
			char numbuf[16];
			sprintf(numbuf,"%c%4d%c",chain_id,nr.res_seq,ins_code);
			nr.pdb_number.assign(numbuf);
			nc.residues.push_back(nr);
			all_type[ci].push_back(MOL_TYPE_UNKNOWN);
		}
		Nuc_Residue &nr=nc.residues.back();

		//--- duplicated atom name (altloc variants) ---//
		int dup=0;
		for(int k=0;k<(int)nr.atoms.size();k++)if(nr.atoms[k].name==atom_name)dup=1;
		if(dup==1)continue;
		Nuc_Atom atom;
		atom.name=atom_name;
		atom.xyz=XYZ(x,y,z);
		nr.atoms.push_back(atom);
	}
	fin.close();
	if(total_atom==0)return 0;

	//---------- type the residues, keep real nucleic chains only ----------//
	for(int i=0;i<(int)all_chain.size();i++)
	{
		Nuc_Chain &nc=all_chain[i];
		vector <string> names;
		int nuc_count=0;
		for(int k=0;k<(int)nc.residues.size();k++)
		{
			names.clear();
			for(int m=0;m<(int)nc.residues[k].atoms.size();m++)names.push_back(nc.residues[k].atoms[m].name);
			all_type[i][k]=Nuc_Residue_Type(nc.residues[k].res_name,names);
			if(all_type[i][k]!=MOL_TYPE_UNKNOWN)nuc_count++;
			//-> a residue whose three-letter name is a standard amino acid
			if(Three2One_III(nc.residues[k].res_name.c_str())!='X')protein_res[i]++;
		}
		//--- decide: at least two nucleotides and not out-numbered by amino acids ---//
		int is_nucleic=0;
		if(nuc_count>=2 && nuc_count>=protein_res[i])is_nucleic=1;
		if(is_nucleic==0)continue;
		if(protein_res[i]>0)
		{
			fprintf(stderr,"WARNING => chain [%c]: %d amino-acid and %d nucleotide residues; "
				"treated as nucleic and the amino-acid part is ignored\n",
				nc.chain_id,protein_res[i],nuc_count);
		}
		//--- keep nucleotide residues only (drop water/ions/ligands) ---//
		Nuc_Chain keep;
		keep.chain_id=nc.chain_id;
		for(int k=0;k<(int)nc.residues.size();k++)
		{
			if(all_type[i][k]==MOL_TYPE_UNKNOWN)continue;
			keep.residues.push_back(nc.residues[k]);
		}
		if((int)keep.residues.size()<2)continue;
		chains.push_back(keep);
	}
	return (int)chains.size();
}
