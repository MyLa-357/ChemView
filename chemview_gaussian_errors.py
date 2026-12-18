"""Recognize diagnostic lines printed by Gaussian, independently of the viewer."""

import re


# Diagnostic examples: liyuanhe211, http://bbs.keinsci.com/thread-4829-1-1.html
# Additional Gaussian output examples: https://hpcwebapps.cit.nih.gov/apps/Gaussian.html
# Match stable fragments so different system paths, counts and timestamps still work.
_ERROR_LINE = re.compile(
    r"""
    (?: --[ \t]* | \*{2,}[ \t]* )? (?:
        # Input, basis, and electronic state
        QPErr\b |
        Illegal\s+IType\s+or\s+MSType\s+generated\s+by\s+parse\b |
        End\s+of\s+file\s+(?: in\s+(?:ZSymb|GetChg) | reading\s+(?:basis\s+center|connectivity) )\b |
        (?:Wanted|Found)\s+an?\s+[\w /-]+\s+as\s+input\b |
        (?:Input\s+Error\s*){2,}[.!]?\s*$ |
        EOF\s+while\s+reading\s+ECP\s+pointer\s+card\b |
        Atomic\s+number\s+out\s+of\s+range\b |
        The\s+combination\s+of\s+multiplicity\s+\d+\s+and\s+\d+\s+electrons\s+is\s+impossible\b |

        # Optimization, scan, and IRC
        Optimization\s+stopped\b | Number\s+of\s+steps\s+exceeded\b |
        Wrong\s+number\s+of\s+negative\s+eigenvalues\b |
        Error\s+in\s+(?:internal\s+coordinate\s+system|InitNF)\b |
        Linear\s+angle\s+in\s+(?:Bend|Tors)\b |
        (?:Bend|Tors|Linear\s+bend)\s+failed\s+for\s+angle\b |
        FormBX\s+had\s+a\s+problem\b | NRF\s+ne\s+Abs\s+NRFX\b |
        New\s+curvilinear\s+step\s+not\s+converged\b | Error\s+imposing\s+constraints\b |
        (?:Problem\s+with\s+the\s+distance\s+matrix|Atoms\s+too\s+close)\b |
        Max(?:imum\s+number\s+of)?\s+corrector\s+steps\s+excee?ded\b |
        GS2\s+Optimization\s+Failure\b | GetHes:\s+LRWHes\s*>\s*LHess\b |

        # Electronic convergence, derivatives, and missing parameters
        Convergence\s+failure\b | (?:SCF\s+Error\s*)+[.!]?\s*$ |
        (?:Inaccurate\s+quadrature\s+in\s+CalDSu|Inv3\s+failed\s+in\s+PCMMkU)\b |
        (?:No\s+solvent\s+atoms\s+in\s+DisRep|No\s+func\s+3rd\s+derivs\s+with)\b |
        R6DS8:\s+Unable\s+to\s+choose\s+the\s+S8\s+parameter\b |
        R6DRCv:\s+No\s+RCov\s+radius\s+available\b |
        R6DC6:\s+No\s+C6\s+coefficient\s+available\b |
        GetVDW:\s+no\s+radius\s+for\s+atom\b |
        Excessive\s+mixing\s+of\s+core\s+and\s+valence\s+orbitals\b |
        Fatal\s+Problem:\s+The\s+smallest\s+alpha\s+delta\s+epsilon\b |
        \*MAX\.\s*CYCLES\* |
        NIJ\s*>\s*Max2\s+in\s+MMCore\b |
        Bad\s+arguments\s+to\s+LAPack\s+or\s+BLAS\s+routine\b |
        Diagonalization\s+in\s+DiagDN\s+via\s+DSPEV\s+failed\b |
        Internal\s+consistency\s+failure\s*\#\s*\d+\s+in\s+GetIJB\b |
        Unable\s+to\s+match\s+L\s+and\s+R\s+vectors\s+in\s+BiOrth\b |
        Tx\s+not\s+orthogonal\s+to\s+T\b |

        # Process termination, files, and memory
        (?:Severe\s+)?Error\s+Message\s*\#\s*(?:2066|2070)\b |
        (?:Error:\s*)? (?:segmentation\s+(?:violation|fault)|illegal\s+(?:instruction|opcode))\b |
        Error\s+termination\s+(?:via\s+Lnk1e|in\s+NtrErr)\b |
        NtrErr\s+Called\s+from\s+\w+\b |
        (?:ntrex1|open-new-file)\b | Internal\s+input\s+file\s+was\s+deleted\b |
        Erroneous\s+(?:read|write)\b | (?:fd\s*=\s*\d+\s+)?g_write\b |
        ntran\s+open\s+failure\s+returned\s+to\s+fopen\b |
        PGFIO/stdio:\s+Permission\s+denied\b |
        Error:\s+Fastmath\s+dispatch\s+table\s+is\s+corrupt\b |
        \d+\s+words\s+are\s+not\s+enough\s+for\s+A[IL]AXAO\b |
        Out[ -]of[ -]memory(?:\s*$|[.:]|\s+error\b) |
        Not\s+enough\s+memory\b | galloc:\s+could\s+not\s+allocate\s+memory\b |
        (?:\w+\s+)?needs?\s+(?:an?\s+additional\s+)?(?:\d+\s+)?(?:more\s+)?words\s+of\s+memory\b |
        Unable\s+to\s+allocate\s+space\s+to\s+process\s+matrices\b
    )
    """,
    re.IGNORECASE | re.ASCII | re.VERBOSE,
)


def is_gaussian_error(line):
    return _ERROR_LINE.match(line.lstrip()) is not None
