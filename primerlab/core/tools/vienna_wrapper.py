import subprocess
import shutil
from pathlib import Path
from typing import Dict, Any, Tuple
from primerlab.core.exceptions import ToolExecutionError
from primerlab.core.logger import get_logger

logger = get_logger()

# Energy parameter sets, as recorded in results
DNA_PARAMETERS = "dna_mathews2004"
RNA_PARAMETERS = "rna_turner2004"


class ViennaWrapper:
    """
    Wrapper for ViennaRNA tools (RNAfold, RNAcofold).
    Gracefully handles missing installation.

    DNA is folded with the DNA energy parameters of Mathews et al. (2004).
    Sequences containing U are treated as RNA.
    """

    _warned = False  # Class-level flag to avoid repeated warnings
    _fallback_warned = False

    def __init__(self):
        self.rnafold_path = shutil.which("RNAfold")
        self.rnacofold_path = shutil.which("RNAcofold")

        if not self.is_available and not ViennaWrapper._warned:
            ViennaWrapper._warned = True
            logger.error(
                "❌ ViennaRNA (RNAfold/RNAcofold) not found in PATH.\n"
                "   This is a required dependency for secondary structure analysis.\n"
                "   Please install it via:\n"
                "   - Linux: sudo apt install vienna-rna\n"
                "   - Conda: conda install -c bioconda viennarna"
            )

    @property
    def is_available(self) -> bool:
        """Check if ViennaRNA tools are available."""
        return self.rnafold_path is not None

    def _run(self, program: str, sequence: str, temp: float) -> Tuple[str, str]:
        """
        Run a ViennaRNA program on one input line.

        Returns:
            Tuple of (stdout, energy parameter set that was used).
        """
        cmd = [program, "--noPS", "-T", f"{temp}"]
        is_rna = "U" in sequence.upper()
        if not is_rna:
            # "DNA" names the parameter set built into ViennaRNA, not a file
            cmd += ["-P", "DNA"]

        process = subprocess.run(
            cmd, input=sequence, capture_output=True, text=True
        )
        if process.returncode != 0:
            raise ToolExecutionError(
                f"{Path(program).name} failed: {process.stderr}", "ERR_TOOL_VIENNA"
            )

        if is_rna:
            return process.stdout, RNA_PARAMETERS

        # Versions without the built-in set look for a file called "DNA", then
        # carry on with RNA parameters and still exit with 0.
        if "can't open file" in process.stderr.lower():
            if not ViennaWrapper._fallback_warned:
                ViennaWrapper._fallback_warned = True
                logger.warning(
                    "This ViennaRNA version has no built-in DNA parameters; "
                    "folding DNA with RNA parameters instead. "
                    "Update ViennaRNA for accurate DNA energies."
                )
            return process.stdout, RNA_PARAMETERS
        return process.stdout, DNA_PARAMETERS

    def fold(self, sequence: str, temp: float = 37.0) -> Dict[str, Any]:
        """
        Calculates secondary structure and MFE (Minimum Free Energy) using RNAfold.
        
        Args:
            sequence: DNA/RNA sequence.
            temp: Temperature in Celsius (default 37.0).
            
        Returns:
            Dict containing 'structure', 'mfe', 'raw', and 'parameters'
            (the energy parameter set used).
        """
        if not self.rnafold_path:
            return {"mfe": 0.0, "structure": "", "error": "RNAfold not found"}

        try:
            stdout, parameters = self._run(self.rnafold_path, sequence, temp)

            # Parse Output
            # Output format:
            # SEQUENCE
            # ..((...)).. (-1.50)
            lines = stdout.strip().splitlines()
            if len(lines) >= 2:
                struct_line = lines[1]
                # Extract structure and MFE
                # Example: "....(((...)))... (-1.50)"
                parts = struct_line.rsplit(" (", 1)
                structure = parts[0].strip()
                mfe_str = parts[1].replace(")", "").strip()
                mfe = float(mfe_str)

                return {
                    "structure": structure,
                    "mfe": mfe,
                    "raw": stdout,
                    "parameters": parameters,
                }
            else:
                raise ToolExecutionError("Unexpected RNAfold output format", "ERR_TOOL_RNAFOLD_PARSE")

        except Exception as e:
            logger.error(f"ViennaRNA fold error: {e}")
            return {"mfe": 0.0, "structure": "", "error": str(e)}

    def cofold(self, seq1: str, seq2: str, temp: float = 37.0) -> Dict[str, Any]:
        """
        Calculates hybridization energy between two sequences using RNAcofold.
        Useful for dimer checks.
        """
        if not self.rnacofold_path:
            return {"mfe": 0.0, "structure": "", "error": "RNAcofold not found"}

        input_seq = f"{seq1}&{seq2}"

        try:
            stdout, parameters = self._run(self.rnacofold_path, input_seq, temp)

            # Parse Output
            # SEQUENCE&SEQUENCE
            # ..((...))&((...)).. (-5.20)
            lines = stdout.strip().splitlines()
            if len(lines) >= 2:
                struct_line = lines[1]
                parts = struct_line.rsplit(" (", 1)
                structure = parts[0].strip()
                mfe_str = parts[1].replace(")", "").strip()
                mfe = float(mfe_str)

                return {
                    "structure": structure,
                    "mfe": mfe,
                    "raw": stdout,
                    "parameters": parameters,
                }
            else:
                raise ToolExecutionError("Unexpected RNAcofold output format", "ERR_TOOL_RNACOFOLD_PARSE")

        except Exception as e:
            logger.error(f"ViennaRNA cofold error: {e}")
            return {"mfe": 0.0, "structure": "", "error": str(e)}
