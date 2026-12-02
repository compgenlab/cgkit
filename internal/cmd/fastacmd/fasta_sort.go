package fastacmd

import (
	"github.com/compgenlab/cgkit/internal/fastxsort"
	"github.com/spf13/cobra"
)

var fastaSortOpts fastxsort.Opts

// fastaSortCmd implements the fasta-sort command.
var fastaSortCmd = &cobra.Command{
	GroupID:     "fastaqcmd",
	Annotations: map[string]string{"since": "v0.8.0"},
	Use:         "fasta-sort <input.fasta|-> [output]",
	Short:       "Sort a FASTA file by name or by sequence",
	Long:        "Sort the records of a FASTA file by name (--by name, the default) or by sequence (--by seq). Output file is optional; defaults to stdout." + fastxsort.LongHelp,
	Args:        cobra.RangeArgs(1, 2),
	RunE: func(cmd *cobra.Command, args []string) error {
		return fastxsort.Run(cmd, args, false, &fastaSortOpts)
	},
}

func init() {
	fastaSortOpts.Register(fastaSortCmd)
}
