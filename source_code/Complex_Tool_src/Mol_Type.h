#pragma once

//==== molecule type definition ====//__2026_10_21__//
//-> used by both PDB_Residue (per-residue) and Complex_Tool (per-chain)
//   MOL_TYPE_PROTEIN is 0 so that a default-constructed PDB_Residue
//   behaves exactly as before this extension.
const int MOL_TYPE_PROTEIN = 0;
const int MOL_TYPE_DNA     = 1;
const int MOL_TYPE_RNA     = 2;
const int MOL_TYPE_UNKNOWN = -1;
//==== molecule type definition ====//over
