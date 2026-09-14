import json
from collections import Counter
from pathlib import Path


PEPTIDE_DIR = Path("data/raw/dbaasp/peptides")


def make_hashable(value):
    """
    Convert nested JSON objects into a representation
    that can be counted with Counter.
    """
    if isinstance(value, dict):
        return json.dumps(value, sort_keys=True, ensure_ascii=False)

    if isinstance(value, list):
        return json.dumps(value, sort_keys=True, ensure_ascii=False)

    if value is None:
        return "Missing"

    return str(value)


def main():
    files = list(PEPTIDE_DIR.glob("*.json"))

    complexity_counts = Counter()
    complexity_sequence_counts = Counter()
    sequences = []

    missing_sequence = 0
    empty_sequence = 0

    monomer_target_activities = 0
    monomer_mic_activities = 0
    monomers_with_target_activity = 0

    mic_unit_counts = Counter()
    mic_target_species_counts = Counter()
    mic_target_species_types = Counter()

    target_species_examples = []

    for file_path in files:
        with file_path.open("r", encoding="utf-8") as file:
            peptide = json.load(file)

        # --------------------------------------------------
        # Complexity
        # --------------------------------------------------

        complexity = peptide.get("complexity")

        if isinstance(complexity, dict):
            complexity_name = complexity.get("name")
        else:
            complexity_name = None

        complexity_label = complexity_name or "Missing"

        complexity_counts[complexity_label] += 1

        # --------------------------------------------------
        # Activity information for monomers
        # --------------------------------------------------

        if complexity_label == "Monomer":
            target_activities = peptide.get("targetActivities") or []

            if target_activities:
                monomers_with_target_activity += 1

            monomer_target_activities += len(target_activities)

            for activity in target_activities:
                measure = activity.get("activityMeasureValue")

                if (
                    isinstance(measure, str)
                    and measure.strip().upper() == "MIC"
                ):
                    monomer_mic_activities += 1

                    # ------------------------------
                    # MIC units
                    # ------------------------------

                    unit = activity.get("unit")

                    unit_label = (
                        str(unit).strip()
                        if unit is not None
                        else "Missing"
                    )

                    mic_unit_counts[unit_label] += 1

                    # ------------------------------
                    # Target species
                    # ------------------------------

                    target_species = activity.get("targetSpecies")

                    mic_target_species_types[
                        type(target_species).__name__
                    ] += 1

                    species_label = make_hashable(
                        target_species
                    )

                    mic_target_species_counts[
                        species_label
                    ] += 1

                    if (
                        target_species is not None
                        and len(target_species_examples) < 10
                    ):
                        target_species_examples.append(
                            target_species
                        )

        # --------------------------------------------------
        # Sequence
        # --------------------------------------------------

        sequence = peptide.get("sequence")

        if sequence is None:
            complexity_sequence_counts[
                (complexity_label, "Missing")
            ] += 1

            missing_sequence += 1
            continue

        sequence = sequence.strip()

        if sequence == "":
            complexity_sequence_counts[
                (complexity_label, "Empty")
            ] += 1

            empty_sequence += 1
            continue

        complexity_sequence_counts[
            (complexity_label, "Present")
        ] += 1

        sequences.append(sequence)

    # --------------------------------------------------
    # Sequence duplicates
    # --------------------------------------------------

    sequence_counts = Counter(sequences)

    unique_sequences = len(sequence_counts)

    duplicated_sequences = sum(
        1
        for count in sequence_counts.values()
        if count > 1
    )

    peptides_in_duplicates = sum(
        count
        for count in sequence_counts.values()
        if count > 1
    )

    # --------------------------------------------------
    # Output
    # --------------------------------------------------

    print(f"Total JSON files: {len(files)}")

    print("\nComplexity:")

    for complexity, count in complexity_counts.most_common():
        print(f"  {complexity}: {count}")

    print("\nSequence availability by complexity:")

    for complexity in [
        "Monomer",
        "Multimer",
        "Multi-Peptide",
        "Missing",
    ]:
        present = complexity_sequence_counts[
            (complexity, "Present")
        ]

        missing = complexity_sequence_counts[
            (complexity, "Missing")
        ]

        empty = complexity_sequence_counts[
            (complexity, "Empty")
        ]

        if present + missing + empty > 0:
            print(
                f"  {complexity}: "
                f"present={present}, "
                f"missing={missing}, "
                f"empty={empty}"
            )

    print("\nSequences:")

    print(f"  Missing sequence: {missing_sequence}")
    print(f"  Empty sequence: {empty_sequence}")
    print(f"  Peptides with sequence: {len(sequences)}")
    print(f"  Unique sequences: {unique_sequences}")

    print(
        f"  Sequences occurring >1 time: "
        f"{duplicated_sequences}"
    )

    print(
        f"  Peptide records involved in duplicates: "
        f"{peptides_in_duplicates}"
    )

    print("\nMonomer activity data:")

    print(
        f"  Monomers with target activity: "
        f"{monomers_with_target_activity}"
    )

    print(
        f"  Total target activity measurements: "
        f"{monomer_target_activities}"
    )

    print(
        f"  MIC measurements: "
        f"{monomer_mic_activities}"
    )

    # --------------------------------------------------
    # MIC units
    # --------------------------------------------------

    print("\nMIC units:")

    for unit, count in mic_unit_counts.most_common():
        print(f"  {unit}: {count}")

    # --------------------------------------------------
    # Target species structure
    # --------------------------------------------------

    print("\nTarget species data types:")

    for data_type, count in mic_target_species_types.most_common():
        print(f"  {data_type}: {count}")

    print(
        f"\nUnique raw target species values: "
        f"{len(mic_target_species_counts)}"
    )

    print("\n10 target species examples:")

    for example in target_species_examples:
        print(f"  {example}")

    print("\nTop 20 raw target species:")

    for species, count in mic_target_species_counts.most_common(20):
        print(f"  {count}: {species}")


if __name__ == "__main__":
    main()