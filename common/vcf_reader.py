"""Read VCF files while preserving the former vcfpy fork's fixes."""

import os
import warnings

import vcfpy


class VariantHeader(vcfpy.Header):
    """Expose both structured and unstructured VCF header lines."""

    def get_lines(self, key):
        """Return header lines matching the requested key in file order."""
        return [line for line in self.lines if line.key == key]


def read_vcf(path=None, *, stream=None):
    """Open a VCF with TBI or CSI indexing and optional contig lengths.

    Prefer TBI when both indexes exist. Return a vcfpy reader that the
    caller must close after use. Preserve parsing errors and warnings
    except the expected warning about missing contig lengths.

    Supply either a filesystem path or a text stream, such as the output
    from bcftools. Streams support sequential reading without an index.
    """
    if (path is None) == (stream is None):
        raise ValueError("Supply either a path or a text stream")
    index = None
    if path is not None:
        path = os.fspath(path)
        for suffix in (".tbi", ".csi"):
            if os.path.exists(path + suffix):
                index = path + suffix
                break

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message='Field "length" not found in header line contig=',
            category=vcfpy.exceptions.FieldInfoNotFound,
        )
        if stream is not None:
            reader = vcfpy.Reader.from_stream(stream)
        else:
            reader = vcfpy.Reader.from_path(path, tabix_path=index)
    reader.header = VariantHeader(reader.header.lines, reader.header.samples)
    return reader
