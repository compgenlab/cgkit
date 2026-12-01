// Package fxout opens FASTA and FASTQ outputs: a local file or stdout,
// gzip-compressed when the name ends in ".gz" or when asked to.
package fxout

import (
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"strings"

	"github.com/compgenlab/cghts/seqio"
	"github.com/compgenlab/cgkit/internal/locator"
)

// Writer writes FASTA or FASTQ records.
type Writer struct {
	fa   *seqio.FastaWriter
	fq   *seqio.FastqWriter
	gz   *gzip.Writer // set only when gzip was asked for and the name did not
	file *os.File     // ...in which case the file is ours to close
}

// Write writes one record; qual is ignored for FASTA.
func (w *Writer) Write(name, comment, seq, qual string) error {
	if w.fq != nil {
		if err := w.fq.WriteRecord(name, comment, seq, qual); err != nil {
			return fmt.Errorf("write FASTQ: %w", err)
		}
		return nil
	}
	if err := w.fa.WriteRecord(name, comment, seq); err != nil {
		return fmt.Errorf("write FASTA: %w", err)
	}
	return nil
}

// Close flushes the output and writes any gzip trailer, so its error is the
// one that says whether the file is whole. Safe to call more than once.
func (w *Writer) Close() error {
	var err error
	switch {
	case w.fq != nil:
		err = w.fq.Close()
	case w.fa != nil:
		err = w.fa.Close()
	}
	w.fq, w.fa = nil, nil
	if w.gz != nil {
		if cerr := w.gz.Close(); err == nil {
			err = cerr
		}
		w.gz = nil
	}
	if w.file != nil {
		if cerr := w.file.Close(); err == nil {
			err = cerr
		}
		w.file = nil
	}
	return err
}

// Open opens path for writing, or stdout for "" or "-". what names the
// output in errors ("output", "--R1"). A name ending in ".gz" is
// gzip-compressed; so is any other output, stdout included, when gz is set.
// A remote locator is refused: outputs are local.
func Open(stdout io.Writer, what, path string, fastq, gz bool) (*Writer, error) {
	toStdout := path == "" || path == "-"
	if !toStdout {
		if err := locator.CheckLocalOutput(what, path); err != nil {
			return nil, err
		}
	}
	if !toStdout && (!gz || strings.HasSuffix(path, ".gz")) {
		// seqio compresses a ".gz" name itself.
		if fastq {
			w, err := seqio.OpenFastqWriter(path)
			if err != nil {
				return nil, fmt.Errorf("open %s: %w", what, err)
			}
			return &Writer{fq: w}, nil
		}
		w, err := seqio.OpenFastaWriter(path)
		if err != nil {
			return nil, fmt.Errorf("open %s: %w", what, err)
		}
		return &Writer{fa: w}, nil
	}

	w := &Writer{}
	out := stdout
	if !toStdout {
		fh, err := os.Create(path)
		if err != nil {
			return nil, fmt.Errorf("open %s: %w", what, err)
		}
		w.file, out = fh, fh
	}
	if gz {
		w.gz = gzip.NewWriter(out)
		out = w.gz
	}
	if fastq {
		w.fq = seqio.NewFastqWriter(out)
	} else {
		w.fa = seqio.NewFastaWriter(out)
	}
	return w, nil
}
