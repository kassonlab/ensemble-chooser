#!/usr/bin/env python3
"""Print protein names picked at random from BMRB_proteins.txt (one name per line).

Input:  01_selection/BMRB_proteins.txt (candidate proteins, one per line)
Output: the picked names, printed to the screen

Usage: python 01_selection/pick_random_proteins.py
"""

import random
from pathlib import Path

# Candidate proteins, one name per line, next to this script.
CANDIDATE_LIST = Path(__file__).parent / "BMRB_proteins.txt"

# How many names to pick.
NUMBER_OF_PICKS = 10


def count_lines(candidate_list_path):
    """Return the number of candidate names in the list."""
    with open(candidate_list_path, "r") as candidate_file:
        return len(candidate_file.readlines())


def pick_random_line_numbers(number_of_picks, number_of_lines):
    """Return random line numbers between 1 and number_of_lines."""
    return [random.randint(1, number_of_lines) for _ in range(number_of_picks)]


def print_protein_names(candidate_list_path, line_numbers):
    """Print the candidate name at each picked line number."""
    with open(candidate_list_path, "r") as candidate_file:
        candidate_lines = candidate_file.readlines()
    for line_number in line_numbers:
        print(candidate_lines[line_number])


def main():
    number_of_lines = count_lines(CANDIDATE_LIST)
    for _ in range(NUMBER_OF_PICKS):
        line_numbers = pick_random_line_numbers(1, number_of_lines)
        print_protein_names(CANDIDATE_LIST, line_numbers)


if __name__ == "__main__":
    main()
