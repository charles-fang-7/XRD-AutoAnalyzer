from itertools import combinations as comb
from pymatgen.core import PeriodicSite
from pymatgen.analysis import structure_matcher
import warnings
from pymatgen.core import periodic_table as pt
import numpy as np
import os
import pymatgen as mg
from pymatgen.core import Composition
from pymatgen import analysis
import multiprocessing
from multiprocessing import Pool, Manager
from pymatgen.core import Structure


class SolidSolnsGen(object):
    """
    Class used to generate hypothetical solid solutions by interpolating
    from a list of stoichiometric reference phases
    """

    def __init__(self, reference_directory):
        """
        Args:
            reference_directory: path to directory containing
                the stoichiometric reference phases (CIFs)
        """

        self.ref_dir = reference_directory
        self.matcher = structure_matcher.StructureMatcher(
            scale=True, attempt_supercell=True, primitive_cell=False,
            comparator=mg.analysis.structure_matcher.FrameworkComparator())
        self.num_cpu = multiprocessing.cpu_count()

    @property
    def soluble_pairs(self):
        """
        Returns:
            matching_pairs: list of tuples containing pairs of soluble compounds
                (denoted by their filenames)
        """

        # Only included ordered structures
        ordered_refs = []
        for fname in os.listdir(self.ref_dir):
            struc = Structure.from_file('%s/%s' % (self.ref_dir, fname))
            if struc.is_ordered:
                ordered_refs.append(fname)
        all_pairs = list(comb(ordered_refs, 2))

        # Get soluble pairs
        with Manager() as manager:
            pool = Pool(self.num_cpu)
            matching_pairs = pool.map(self.are_soluble, all_pairs)
            matching_pairs = [pair for pair in matching_pairs if pair != None]
            return matching_pairs


    def are_soluble(self, pair):
        """
        Predict whether a pair of compounds are soluble with one another.

        Args:
            pair_info: a tuple containing containing two compounds
                denoted by their filenames
        Returns:
            The pair of compounds, if they are soluble.
            Otherwise, Nonetype is returned.
        """

        reference_directory = self.ref_dir

        cmpd_A, cmpd_B = pair[0], pair[1]
        struc_A = Structure.from_file('%s/%s' % (reference_directory, cmpd_A))
        formula_A = struc_A.composition.reduced_formula
        struc_B = Structure.from_file('%s/%s' % (reference_directory, cmpd_B))
        formula_B = struc_B.composition.reduced_formula

        if formula_A != formula_B:
            if self.matcher.fit(struc_A, struc_B):
                solubility = True
                comp_A = Composition(formula_A)
                comp_B = Composition(formula_B)
                probable_oxis_A = comp_A.oxi_state_guesses()
                probable_oxis_B = comp_B.oxi_state_guesses()
                if len(probable_oxis_A) == 0: ## This occurs for metals, in which case we'll just use atomic radii
                    oxi_dict_A = {}
                    for elem in [str(f) for f in comp_A.elements]:
                        oxi_dict_A[elem] = 0.0
                else: ## Take most probable list of oxidation states
                    oxi_dict_A = probable_oxis_A[0]
                if len(probable_oxis_B) == 0:
                    oxi_dict_B = {}
                    for elem in [str(f) for f in comp_B.elements]:
                        oxi_dict_B[elem] = 0.0
                else:
                    oxi_dict_B = probable_oxis_B[0]
                try:
                    struc_B = self.matcher.get_s2_like_s1(struc_A, struc_B)
                except ValueError: ## Sometimes order matters
                    struc_A = self.matcher.get_s2_like_s1(struc_B, struc_A)
                index = 0
                # --- 内部核心函数：混合策略获取半径 ---
                def get_robust_radii(element_str, oxi_state):
                    """
                    获取可能的半径列表。
                    逻辑：尽可能获取离子半径。如果发现数据缺失（KeyError），则补充原子半径。
                    """
                    radii_list = []
                    el_obj = pt.Element(element_str)
                    atomic_r = el_obj.atomic_radius
                    
                    # 标记是否发生了数据缺失
                    missing_data_encountered = False

                    if oxi_state == 0:
                        # 0价直接用原子半径
                        if atomic_r is not None: radii_list.append(atomic_r)
                        return radii_list

                    if oxi_state.is_integer():
                        # --- 情况 A: 整数价态 ---
                        try:
                            r = el_obj.ionic_radii[oxi_state]
                            radii_list.append(r)
                        except KeyError:
                            missing_data_encountered = True
                    else:
                        # --- 情况 B: 非整数价态 (如 2.5) ---
                        floor_oxi = int(np.floor(oxi_state))
                        ceil_oxi = int(np.ceil(oxi_state))
                        
                        # 1. 尝试向下取整
                        try:
                            r_floor = el_obj.ionic_radii[floor_oxi]
                            radii_list.append(r_floor)
                        except KeyError:
                            missing_data_encountered = True # 标记：floor 没找到
                        
                        # 2. 尝试向上取整
                        try:
                            r_ceil = el_obj.ionic_radii[ceil_oxi]
                            radii_list.append(r_ceil)
                        except KeyError:
                            missing_data_encountered = True # 标记：ceil 没找到

                    # --- 最终决策 ---
                    # 如果遇到了任何数据缺失（哪怕只缺了一个），或者列表本身就是空的
                    # 我们就把原子半径加进去作为“保底”
                    if missing_data_encountered or len(radii_list) == 0:
                        if atomic_r is not None and atomic_r not in radii_list:
                            radii_list.append(atomic_r)
                            # Optional: 打印警告方便调试
                            # print(f"Notice: Using atomic radius fallback for {element_str} (valence {oxi_state}) due to missing ionic data.")

                    return missing_data_encountered, radii_list

                # --- Radius Check Loop ---
                for (site_A, site_B) in zip(struc_A, struc_B):
                    elem_A = site_A.specie.symbol
                    elem_B = site_B.specie.symbol
                    
                    if solubility:
                        site_A_oxi = oxi_dict_A.get(elem_A, 0.0)
                        site_B_oxi = oxi_dict_B.get(elem_B, 0.0)

                        # 使用新逻辑分别获取列表
                        # 现在的列表中可能混合了 [离子半径, 原子半径]
                        missing_A, possible_rA = get_robust_radii(elem_A, site_A_oxi)
                        missing_B, possible_rB = get_robust_radii(elem_B, site_B_oxi)
                        # 如果有任何一方缺失ionic数据，则确保原子半径被包含在列表中
                        if missing_A or missing_B:
                            atomic_A = pt.Element(elem_A).atomic_radius
                            atomic_B = pt.Element(elem_B).atomic_radius
                            if atomic_A is not None and atomic_A not in possible_rA:
                                possible_rA.append(atomic_A)
                            if atomic_B is not None and atomic_B not in possible_rB:
                                possible_rB.append(atomic_B)

                        # 如果完全没有任何半径数据，无法比较，跳过
                        if not possible_rA or not possible_rB: 
                            continue 

                        # 4. 全排列计算半径差 (Hume-Rothery Check)
                        # 只要 A 的列表和 B 的列表中，存在哪怕一对半径满足 <15% 差异，
                        # 我们就认为这一对原子在尺寸上是兼容的。
                        possible_diffs = []
                        for rA in possible_rA:
                            for rB in possible_rB:
                                if rA is not None and rB is not None:
                                    diff = abs(float(rA) - float(rB))/max([float(rA), float(rB)])
                                    possible_diffs.append(diff)
                        
                        if possible_diffs:
                            # 只要最小值大于 0.2，说明穷尽了所有可能性（包括原子半径），原版值为 0.15
                            # 依然找不到匹配的尺寸，这才判定为不互溶。
                            if min(possible_diffs) > 0.2:
                                solubility = False
                        else:
                            solubility = False

                if solubility == True:
                    return [cmpd_A, cmpd_B]

    def generate_solid_solns(self, pair, num_solns=3):
        """
        From a given pair of soluble compounds, interpolate a list
        of solid solutions.

        Args:
            pair: a list containing two compounds denoated by
                their filenames
            num_solns: number of solid solutions to interpolate
                between each pair of compounds
        Returns:
            interp_structs: a list of interpolated solids solutions
                (pymatgen Structure objects)
        """

        struc_A = Structure.from_file('%s/%s' % (self.ref_dir, pair[0]))
        struc_B = Structure.from_file('%s/%s' % (self.ref_dir, pair[1]))

        try:
            struc_B = self.matcher.get_s2_like_s1(struc_A, struc_B)
        except ValueError:
            struc_A = self.matcher.get_s2_like_s1(struc_B, struc_A)

        # If a good match cannot be made, ignore this pair
        if (struc_A is None) or (struc_B is None):
            return None, None

        else:

            # Create dummy structures but save original species and occupancies (needed for interpolation)
            index = 0
            A_species = []
            for site in struc_A:
                site_dict = site.as_dict()
                A_species.append(site_dict['species'][0]['element'])
                site_dict['species'] = []
                site_dict['species'].append({'element': 'Li', 'oxidation_state': 0.0, 'occu': 1.0})
                struc_A[index] = PeriodicSite.from_dict(site_dict)
                index += 1

            index = 0
            B_species = []
            for site in struc_B:
                site_dict = site.as_dict()
                B_species.append(site_dict['species'][0]['element'])
                site_dict['species'] = []
                site_dict['species'].append({'element': 'Li', 'oxidation_state': 0.0, 'occu': 1.0})
                struc_B[index] = PeriodicSite.from_dict(site_dict)
                index += 1

            # Interpolate structure but ignore the first returned entry (this is just an end-member)
            interp_structs = struc_A.interpolate(struc_B, nimages=num_solns, interpolate_lattices=True)[1:]

            soln_interval = 1.0/(num_solns + 1)
            soln_fractions = [0.0, soln_interval]
            while not np.isclose(soln_fractions[-1], 1.0, atol=0.01):
                next_fraction = round(soln_fractions[-1] + soln_interval, 2)
                soln_fractions.append(next_fraction)
            soln_fractions = soln_fractions[1:-1] # Remove 0.0 and 1.0

            index = 0
            for (A, B) in zip(A_species, B_species):
                if A == B:
                    for i in range(num_solns):
                        site_dict = interp_structs[i][index].as_dict()
                        site_dict['species'] = []
                        site_dict['species'].append({'element': A, 'oxidation_state': 0.0, 'occu': 1.0})
                        interp_structs[i][index] = PeriodicSite.from_dict(site_dict)

                else:
                    for i in range(num_solns):
                        site_dict = interp_structs[i][index].as_dict()
                        site_dict['species'] = []
                        c1 = 1 - soln_fractions[i]
                        c2 = soln_fractions[i]
                        site_dict['species'].append({'element': A, 'oxidation_state': 0.0, 'occu': c1})
                        site_dict['species'].append({'element': B, 'oxidation_state': 0.0, 'occu': c2})
                        interp_structs[i][index] = PeriodicSite.from_dict(site_dict)

                index += 1

            return interp_structs

    @property
    def all_solid_solns(self):
        """
        Returns:
            all_solid_solns: a list of interpolated pymatgen Structure
                objects associated with hypothetical solid solutions
        """

        soluble_pairs = self.soluble_pairs

        all_solid_solns = []
        for pair in soluble_pairs:
            solid_solutions = self.generate_solid_solns(pair)
            if solid_solutions != None:
                for struc in solid_solutions:
                    all_solid_solns.append(struc)

        return all_solid_solns



def main(reference_directory):

    ns_generator = SolidSolnsGen(reference_directory)

    solid_solns = ns_generator.all_solid_solns

    for struc in solid_solns:

        # Name file according to its composition and space group
        filepath = '%s/%s_%s.cif' % (reference_directory, struc.composition.reduced_formula,
            struc.get_space_group_info()[1])

        # Do not write if a known stoichiometric reference phase already exists
        if filepath.split('/')[1] not in os.listdir(reference_directory):
            struc.to(filename=filepath, fmt='cif')


