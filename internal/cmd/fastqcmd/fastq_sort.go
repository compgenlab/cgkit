package fastqcmd

import (
	"github.com/compgenlab/cgkit/internal/fastxsort"
	"github.com/spf13/cobra"
)

var fastqSortOpts fastxsort.Opts

// fastqSortCmd implements the fastq-sort command.
var fastqSortCmd = &cobra.Command{
	GroupID:     "fastaqcmd",
	Annotations: map[string]string{"since": "v0.8.0"},
	Use:         "fastq-sort <input.fastq|-> [output]",
	Short:       "Sort a FASTQ file by name or by sequence",
	Long:        "Sort the records of a FASTQ file by name (--by name, the default) or by sequence (--by seq). Output file is optional; defaults to stdout." + fastxsort.LongHelp,
	Args:        cobra.RangeArgs(1, 2),
	RunE: func(cmd *cobra.Command, args []string) error {
		return fastxsort.Run(cmd, args, true, &fastqSortOpts)
	},
}

func init() {
	fastqSortOpts.Register(fastqSortCmd)
}
