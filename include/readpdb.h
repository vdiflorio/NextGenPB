#ifndef READPDB_H
#define READPDB_H

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <cctype>
#include <cstdlib>

#include <nanoshaper.h>

/**
 * Appends the ATOM and HETATM records of a PDB file to atoms, with charge
 * and radius 0. Exits if the file cannot be opened.
 */
void read_pdb (const std::string& filename, std::vector<NS::Atom>& atoms);

/**
 * Sets the radius of the atoms that match a line of the radius file:
 *   atom_name radius
 *   atom_name res_name radius
 *   atom_name res_name chain_id radius
 *   atom_name res_name res_num chain_id radius
 * Atom names match on their first 4 characters, residue names on the
 * first 3; '!' starts a comment. If several lines match an atom, the last
 * one wins. Exits if the file cannot be opened.
 */
void load_radii (const std::string& filename, std::vector<NS::Atom>& atoms);

/** As load_radii, for the charges. */
void load_charges (const std::string& filename, std::vector<NS::Atom>& atoms);

/**
 * Writes atoms as PQR ATOM records, numbered from 1.
 * Exits if the file cannot be opened.
 */
void write_pqr (const std::string& filename, const std::vector<NS::Atom>& atoms);

/**
 * One line of a radius or charge file, in the formats of load_radii, read
 * into atom. Returns the number of fields (2 to 5), 0 for any other number.
 */
int parse_line_to_atom_radius (const std::string& line, NS::Atom& atom);
int parse_line_to_atom_charge (const std::string& line, NS::Atom& atom);

#endif