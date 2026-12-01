package samcmd

import "github.com/spf13/cobra"

func InitCmd(rootCmd *cobra.Command) {
	rootCmd.AddCommand(samCatCmd)
	rootCmd.AddCommand(samCountCmd)
	rootCmd.AddCommand(samExportCmd)
	rootCmd.AddCommand(samFilterCmd)
	rootCmd.AddCommand(samStatsCmd)
	rootCmd.AddCommand(samToFastaCmd)
	rootCmd.AddCommand(samToFastqCmd)
	rootCmd.AddCommand(samVcfCountCmd)
	rootCmd.AddGroup(&cobra.Group{ID: "samcmd", Title: "SAM/BAM/CRAM"})
}
