"""Wild-type restoration donors."""

from dataclasses import dataclass

from .primers import overlap_oligos
from .spedit import reverse_complement


OLIGO_EXTENSION = 20


@dataclass(frozen=True, slots=True)
class PcrDonor:
    """WT amplicon with zero-based, end-exclusive reference bounds."""

    start: int
    end: int
    left_arm: str
    right_arm: str

    @property
    def sequence(self):
        return self.left_arm + self.right_arm

    @property
    def reverse(self):
        return reverse_complement(self.sequence)

    @property
    def total_length(self):
        return self.end - self.start


def pcr_donor(reference, cut, pair, arm_length=80, window=300):
    """Recover the WT product from the insertion-checking pair's positions."""
    cut_left, cut_right = cut
    if cut_right != cut_left + 1:
        raise ValueError("cut coordinates must describe adjacent bases")
    if arm_length < 1 or window <= arm_length:
        raise ValueError("donor arm length and primer window are invalid")
    if pair.forward_start is None or pair.reverse_end is None:
        raise ValueError("primer positions are required for the PCR donor")

    reference = reference.upper()
    window_start = max(0, cut_left - window)
    start = window_start + pair.forward_start
    end = window_start + pair.reverse_end + 1
    if not 0 <= start < cut_left < end <= len(reference):
        raise ValueError("PCR donor must span the cut within the reference")
    if cut_left - start < arm_length or end - cut_left < arm_length:
        raise ValueError("PCR donor does not contain complete homology arms")
    sequence = reference[start:end]
    if len(sequence) != pair.wt_product_size:
        raise ValueError("WT amplicon length does not match Primer3")
    if (
        not sequence.startswith(pair.forward)
        or not sequence.endswith(reverse_complement(pair.reverse))
    ):
        raise ValueError("donor primer sequences do not match the reference")

    return PcrDonor(start, end, reference[start:cut_left], reference[cut_left:end])


@dataclass(frozen=True, slots=True)
class RestorationDonor:
    arm_length: int
    left_arm: str
    right_arm: str

    @property
    def sequence(self):
        return self.left_arm + self.right_arm

    @property
    def reverse(self):
        return reverse_complement(self.sequence)

    @property
    def total_length(self):
        return len(self.sequence)

    @property
    def oligos(self):
        if self.arm_length < OLIGO_EXTENSION:
            raise ValueError("homology arms are too short for HR oligos")
        junction = len(self.left_arm)
        return overlap_oligos(
            self.sequence,
            junction - OLIGO_EXTENSION,
            junction + OLIGO_EXTENSION,
        )


def build_donor(reference, cut, arm_length):
    """Join the wild-type sequence on each side of a cut."""
    cut_left, cut_right = cut
    if cut_right != cut_left + 1:
        raise ValueError("cut coordinates must describe adjacent bases")
    if (
        not isinstance(arm_length, int)
        or isinstance(arm_length, bool)
        or arm_length < 1
    ):
        raise ValueError("arm length must be a positive integer")

    reference = reference.upper()
    if not 0 < cut_left < len(reference):
        raise ValueError("cut is outside the reference sequence")
    if cut_left < arm_length or len(reference) - cut_left < arm_length:
        raise ValueError("reference does not contain complete homology arms")

    return RestorationDonor(
        arm_length=arm_length,
        left_arm=reference[cut_left - arm_length:cut_left],
        right_arm=reference[cut_left:cut_left + arm_length],
    )
