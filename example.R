# Run from the project root with Rscript --vanilla.
calculate <- function(d) {
    stopifnot(nrow(d) > 0L, !anyNA(d))
    stopifnot(!anyDuplicated(d[c("pair","label")]), all(d$first %in% 0:1), all(d$second %in% 0:1))
    do.call(rbind,lapply(split(d,d$pair),function(g){
        shared <- sum(g$first==1 & g$second==1)
        total <- sum(g$first==1 | g$second==1)
        stopifnot(total>0)
        data.frame(pair=g$pair[1],first=sum(g$first),second=sum(g$second),
                   shared=shared,union=total,jaccard_pct=round(100*shared/total,1))
    }))
}

main <- function() {
    d <- read.delim("data/example/input.tsv", stringsAsFactors = FALSE)
    out <- calculate(d)
    for (folder in c("results/tables", "results/figures"))
        dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    write.table(out, "results/tables/overlap.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
    png("results/figures/overlap.png", width = 1650, height = 990, res = 165)
    on.exit(dev.off())
    par(mar = c(4, 5, 4, 2), las = 1, fg = "#153c50", col.main = "#153c50")
    cols <- c("#116b69", "#a64b26")

    pos <- barplot(out$jaccard_pct,names.arg=paste("Pair",out$pair),ylim=c(0,100),col=cols,
                   border=NA,main="Shared peak labels as a percentage of the union")
    text(pos,out$jaccard_pct+6,sprintf("%d of %d   (%.1f%%)",out$shared,out$union,out$jaccard_pct))
    mtext("Synthetic reports   |   Six labels per replicate",1,2.6)
}

if (sys.nframe() == 0L) main()
