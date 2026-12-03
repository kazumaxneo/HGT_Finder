# HGT_Finder

**GTDBの分類とDIAMONDのタンパク質ヒットを使い、遺伝子と連続領域のHGT候補を探索するツールです。** ORFごとの類似性スコア、既定で5 ORFの移動平均、候補領域、オフラインで動くレポートを出力します。**0.1.5** では、宿主の系統樹を使って各ORFの枝長を比較できます。

近縁の境界を門・綱・目・科・属から指定できます。サンキープロットは一つのHTML内で5階層をボタンで切り替え、contig・座標・候補領域で絞り込めます。

## サンキープロットの例

LKSZ1（`GCF_040436315.1`）の全3,306 ORFを、GTDB R232の全199,923代表ゲノム・618,638,921タンパク質へ検索した結果です。**以下の図は配列一致の品質下限0.5を分類表示に適用しています。**

### 属で表示

![LKSZ1の属別サンキープロット。品質下限0.5、全3306 ORF。](docs/images/LKSZ1_genus_quality_0_5.svg)

宿主属 *Synechocystis* への割り当て1,751 ORF、別属697、同点116、支持種数不足248、低品質で由来判定保留347、有効ヒットなし147です。

### 門で表示

![LKSZ1の門別サンキープロット。品質下限0.5、全3306 ORF。](docs/images/LKSZ1_phylum_quality_0_5.svg)

宿主と同じCyanobacteriotaへの割り当て2,780 ORF、別門27、支持種数不足5、低品質347、有効ヒットなし147です。線の太さはORF数で、各ORFは1票です。

[操作できるHTML例と分類TSV](docs/examples/LKSZ1/)も同梱しています。リポジトリをダウンロードし、`docs/examples/LKSZ1/sankey.html`をブラウザーで開いてください。GitHubのファイル画面ではHTMLを実行しません。門・綱・目・科・属の切り替え、ORF一覧、座標の絞り込み、SVG保存を利用できます。公開例には生のDIAMONDヒットや全参照DBは含めていません。

**サンキーは最高ヒットの所属先を示す探索図です。HGTの確定判定、歴史的なドナー、転移方向、汚染率を示しません。** GUNCの判定値も計算していません。例の品質条件は分類表示に適用したもので、付属するORF/windowスコアと候補領域は2026-10-09の品質条件追加前の解析結果を保持しています。

## インストール

Python 3.10以上、Biopython、DIAMONDを使います。DIAMONDは別途インストールし、`diamond`をPATHに置いてください。

```sh
git clone https://github.com/kazumaxneo/HGT_Finder.git
cd HGT_Finder
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
HGT_Finder --help
HGT_Finder --version
```

CLI名は`HGT_Finder`です。既存のローカル利用との互換性のため`gtdb-hgt`も同じ機能を呼び出します。Pythonモジュール名は`gtdb_hgt`で、`python -m gtdb_hgt`でも実行できます。

## 最初の実行

対応するDIAMOND DB、参照FAA、GTDB分類表があれば、翻訳済みCDSを含むGenBankから一コマンドで検索・集計・レポート作成まで実行できます。既定の相互ベストヒット検索は、DIAMOND DBと同じフォルダにある `proteins.faa` を使います。別の場所にある場合は `--reference-faa` で指定します。

```sh
HGT_Finder run \
  --genbank /path/to/query.gbk \
  --db /path/to/gtdb_db/proteins.dmnd \
  --taxonomy /path/to/gtdb_db/taxonomy.tsv \
  --query-genome GCF_040436315.1 \
  --threads 32 \
  --sankey \
  --out runs/query_genus \
  --database-label 'GTDB R232 representatives'
```

`--query-genome`には実際のクエリゲノムのaccessionを指定します。分類表にないクエリは、代わりに`--query-taxonomy`へ7階層のGTDB lineageを渡します。

```text
d__Bacteria;p__Cyanobacteriota;c__Cyanobacteriia;o__Cyanobacteriales;f__Microcystaceae;g__Synechocystis;s__Synechocystis sp040436315
```

FAAを用意済みなら`--genbank`の代わりに`--query-faa query.faa --genes genes.tsv`を指定します。genes TSVの必須列は`orf_id`, `contig`, `start`, `end`です。座標は1-based、両端を含みます。`gene`, `product`, `strand`も指定できます。GenBankで翻訳のないCDSは`excluded_cds.tsv`へ記録します。

## 参照DBを作る

ゲノムごとのFAAディレクトリ、またはtarアーカイブとGTDB分類TSVを用意します。FAAファイル名に`GCA_`または`GCF_`のaccessionが必要です。

```sh
HGT_Finder build-db \
  --proteins /path/to/gtdb_proteins_aa_reps_r232.tar.gz \
  --taxonomy /path/to/gtdb_taxonomy.tsv \
  --out /path/to/gtdb_db \
  --threads 32 \
  --database-label 'GTDB R232 representatives'
```

タンパク質IDを`genome_accession::original_protein_id`に変換し、DBに実際に収録したゲノムの分類表を保存します。分類がないゲノムはスキップし、`database.json`に記録します。GTDB-Tkのマーカー参照データだけでは、全タンパク質blastp用DBを作れません。変換FAAとDIAMOND DBを保存するディスク容量も必要です。

既存DBのIDには`--subject-map`で`sseqid`と`genome_id`の対応TSVを指定できます。分類表がDBの収録範囲より広い場合は、`--reference-genomes`で実際の収録ゲノムに限定してください。`RS_`／`GB_`接頭辞は扱いますが、GCAとGCFを自動的に同一視しません。

## 既定の設定

| 項目 | 既定値 |
|---|---|
| 近縁群の境界 `--close-rank` | genus（同属） |
| 遠縁群の集計 `--donor-rank` | genus |
| 検索件数上限 `--max-target-seqs` | 0（件数上限なし） |
| DIAMOND感度 `--sensitivity` | very-sensitive |
| E-value `--evalue` | 1e-5 |
| 採点対象 `--hit-mode` | 相互ベストヒット（`rbh`） |
| 遠縁群の採点 `--distal-score` | 最上位ヒット1種（`top-hit`） |
| query／subject coverage | 順方向・逆方向とも各0.8以上 |
| 品質下限 `--min-hit-quality` | 0.5以上 |
| 自己参照の除外 `--self-exclude-rank` | 同じGTDB種 |
| 近縁参照種数 `--min-close-species` | 3 |
| 遠縁群の支持種数 `--min-donor-species` | 2 |
| 移動平均 `--window` | 隣接5 ORF |
| 平均に必要な有効ORF `--min-valid` | 3 |
| windowを分ける遺伝子間距離 `--max-gap-bp` | 10,000 bp超 |
| 仮のORF・領域閾値 `--threshold` | 0.15 |
| 候補の最小長 `--min-region-orfs` | 3 ORF |
| サンキーの僅差 `--sankey-margin` | 0.01（1%以下） |

検索件数上限なしでも、感度・マスキング・有意性条件・DIAMONDの探索の制約は残ります。

E-valueの既定値は `1e-5` です。`run` では順方向・逆方向・自己比較に同じ設定を使います。以前の `1e-10` で保存した検索結果に新しい閾値を適用する場合は、順方向検索もやり直してください。

既定の相互ベストヒットモードでは、80%以上の条件を満たす相互ベストヒットが0件のORFだけ、順方向と逆方向の両方でクエリと参照それぞれのカバレッジを50%に下げて再評価します。この場合の `orf_scores.tsv` のフラグは `rbh_50pct_fallback` で、HTMLの **Flags** 列に **50% RBH fallback** と表示します。80%だけで比較するには `--no-rbh-coverage-fallback` を指定します。

## ORFスコアと領域候補

1. 有意性・両配列のカバレッジ・自己除外の条件を通過したヒットをGTDB種ごとにまとめます。各種の最良タンパク質を全クエリタンパク質に逆検索し、元のORFが一意に最上位で、逆方向も両配列のカバレッジが80%以上のヒットを採点に使います。系統樹の参照数上限は作図時に適用します。
2. 各ヒットのビットスコアを、クエリタンパク質を自分自身と比較したビットスコアで割ります。近縁群では、有効ヒット種数 `N` から `k = max(2, min(ceil(N/2), max(5, ceil(sqrt(N)))))` を求め、上位 `k` 種の正規化値の中央値を計算します。遠縁群では、支持種数の条件を通過した分類群から正規化値の最上位を採用します。
3. 遠縁側の正規化値から近縁側の正規化値を引いた値をORFスコアとします。
4. 品質・支持条件を満たすORFの移動平均を計算し、閾値以上が連続した部分を候補領域として出力します。

近縁3種が330・340・350、遠縁のある属の2種が430・450、自己比較が500なら、近縁の上位2種の中央値は正規化後に0.690、遠縁側は0.900で、ORFスコアは0.210です。レポートの **Normalized bit score (close / distal)** に両方の正規化値、**Same-genus species used** に `2 of 3 species`、**Species used from candidate genus** に `1 of 2 species` と表示します。同じORF内ではすべてのヒットの分母が共通です。

`N` が10、25、100種の場合は、それぞれ上位5、5、10種を使います。`--distal-score median` を指定すると遠縁側にも中央値を使います。従来の順方向検索だけで採点する場合は `--hit-mode forward` を指定します。その場合の既定カバレッジは各60%です。`--score-method all-hits` では全ヒット中央値を使い、`--hit-mode forward` と併用した場合の既定カバレッジは各50%です。採点法のみを比較する場合は、両方の実行で `--min-query-cover` と `--min-subject-cover` に同じ値を指定してください。

正の値は遠縁側との類似が優勢、負の値は近縁側が優勢という意味です。**スコアも閾値0.15も、校正済みのHGT確率ではありません。**

近縁ヒットがない場合は既定の`--missing-close zero`で、未検出を明記して近縁の観測値を0として扱います。これは生物学的な遺伝子の不在を意味しません。`--missing-close na`ならwindowから除外します。件数上限なしの検索が確認できない外部ヒットには、zero方針を自動でNAへ変更します。

NAやwindow対象外のORFは平均へ含めません。contig境界と大きな遺伝子間距離でwindowを分割します。短い端のwindowにはフラグを付けます。GenBankで原点をまたぐと注釈されたCDSは、遺伝子単体では通常の条件で判定し、線形windowから除外します。領域境界は選ばれたORFの範囲で、転移の切断点ではありません。

## 配列一致の品質スコア

[WAAFLEの実装](https://github.com/biobakery/waafle/blob/master/waafle/utils.py)と[遺伝子上の評価](https://github.com/biobakery/waafle/blob/master/waafle/waafle_orgscorer.py)を参考に、全長タンパク質ORFへの単一ヒットを次で評価します。

```text
品質 = (アミノ酸一致率 / 100) × query coverage × subject coverage
```

一致率60%、両coverage 98%なら0.57624。一致率33.1%、query 98%、subject 97%なら約0.31465。一致率90%でも両coverage 50%なら0.225です。

`--min-hit-quality 0.5`が既定値です。0.5以上を残し、0.5未満は由来判定を保留します。例えば`--min-hit-quality 0.6`へ変更でき、0なら品質による除外を無効にします。

比較ヒットを削除せず、bit scoreで順位・中央値を計算した後に品質を確認します。全体の最高bit-scoreヒットが下限未満ならORFスコアはNA、正のORFスコアでは選択した遠縁群の最良bit-scoreヒットにも同じ下限を要求します。弱い最高ヒットを別の分類群や宿主のヒットに置き換えません。

WAAFLE本来の塩基配列解析と異なり、contig端補正や複数HSPの位置別統合は行いません。タンパク質用閾値0.5の感度・特異度は未校正で、WAAFLEそのものの結果を再現するものではありません。品質・E-value・HGTの相対スコアは別の指標です。

## 再検索せず設定を変更する

保存した14列DIAMONDヒットから、近縁範囲やwindow、品質下限を変更できます。

```sh
HGT_Finder analyze \
  --hits runs/query_genus/hits.tsv.gz \
  --self-hits runs/query_genus/self_hits.tsv \
  --genes runs/query_genus/input/genes.tsv \
  --taxonomy /path/to/gtdb_db/taxonomy.tsv \
  --query-genome GCF_040436315.1 \
  --close-rank family --window 5 --min-hit-quality 0.5 \
  --sankey --out runs/query_family
```

ヒットの列順は次の通りです。

```text
qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen
```

外部ヒットには、件数上限なしを確認した場合だけ`--assume-unlimited-hits`を指定します。出力フォルダーは毎回新しく作成し、既存結果を上書きしません。

### 分類表示だけを変更する

```sh
HGT_Finder sankey \
  --run-dir runs/query_genus \
  --min-hit-quality 0.5 \
  --out runs/query_sankey_0_5
```

**`sankey`は検索やHGTスコアの再計算をしません。** 品質下限を分類表示へ適用し、元のORF/windowスコア・候補領域を保持します。HGTのスコアや領域にも新しい品質条件を反映する場合は`analyze`を使います。

保存済み分類TSVの再利用は、方式・支持種数・僅差設定が同じ場合に行います。属別ヒット集計からの再生成には`--close-rank genus --donor-rank genus`で解析した結果が必要です。上位階層の中央値は属別集計から復元できないため空欄とします。保存集計による中央値方式は属のみで、通常の`run`／`analyze`では種別ヒットから各階層を評価します。

品質情報がない古い結果には、`--quality-audit /path/to/top_hit_quality.tsv`を渡します。`scripts/audit_all_top_hit_quality.py`が古いSQLiteと生ヒットから元の最高ヒットを回収します。監査の完了、元の分類TSVのハッシュ、ORFのID・座標、品質計算を照合します。品質情報のない結果をそのまま描く場合は`--min-hit-quality 0`を指定します。

## サンキープロットの操作と判定

`run`／`analyze`に`--sankey`を付けると、追加ライブラリーやCDNを使わない`sankey.html`を出力します。

- 左はcontig、右は最高ヒットの分類群、線の太さはORF数です。
- 門・綱・目・科・属を切り替えても、対象領域・contig・座標の条件を保ちます。
- 線をクリックするとORF一覧を絞れます。一致率、両coverage、品質スコアも確認できます。
- 宿主と同じ分類群は青緑、他分類群は別色、同点・支持不足・低品質・評価不能は灰色です。
- SVG保存と階層ごとのTSV出力を利用できます。

最高bit scoreが一意ならその所属先を表示します。別群と同点なら曖昧、最高群の全有効ヒットの種数が2未満なら支持種数不足とし、より弱い群で置き換えません。上位2群の相対差が1%以下でも、一意の最高値なら所属先を表示し`near_tie`を記録します。支持種数は最高値付近のヒットだけの数ではありません。

`--sankey-rank`は初期表示、`--sankey-max-contigs 20`／`--sankey-max-taxa 12`は集約数を指定します。小さな群を「その他」にまとめても票数は保存します。従来の中央値比較は`--sankey-method median --sankey-margin 0.05`で使えます。

LKSZ1のnif例はcontig_1の291,513–313,504 bp、27 ORFです。公開図でこの座標を指定できます。品質0.5以上25 ORF、低品質1、有効ヒットなし1です。属では13が別属へ割り当てられ、同点5、支持不足7で、宿主属への割り当ては0です。門では品質を満たす25 ORFが宿主と同じCyanobacteriotaにまとまります。同じ門への割り当てはHGTの否定を意味しません。

## 宿主樹と遺伝子樹の枝長比較

### 全ORFの遺伝子樹を作って可視化する

`run` に宿主のNewick系統樹と `build-db` が出力した `proteins.faa` を渡すと、全ORFを対象に遺伝子樹を作り、メインレポートの各ORFから枝長散布図を開けます。DIAMOND、MAFFT、FastTreeが必要です。宿主樹の末端名は参照DBのゲノムIDと揃えます。クエリも宿主樹に含めます。

~~~sh
HGT_Finder run --genbank query.gbk --db db/proteins.dmnd --taxonomy db/taxonomy.tsv --query-genome GCF_000000000.1 --host-tree host.nwk --reference-faa db/proteins.faa --tree-jobs 8 --out run
~~~

検索済みの `run` から作図するには、次のコマンドを使います。以前の実行結果にクエリのゲノムIDが記録されていない場合は `--query-tip` を、翻訳済みのFASTAを別の場所に置いた場合は `--query-faa` を指定します。`analyze` でも `--query-faa`、`--host-tree` と `--reference-faa` を指定すれば同じ作図を行います。

~~~sh
HGT_Finder infer-phylogenies --run-dir run --host-tree host.nwk --query-tip GCF_000000000.1 --reference-faa db/proteins.faa --tree-jobs 8 --out plots
~~~

種ごとの保存済み最上位ヒットから、両配列のアラインメント区間が80%以上を覆う参照を選び、逆検索で元のORFが一意に最上位になるものを残します。各遺伝子について、近縁種・別属の高スコア参照・属の多様性を考慮して最大48種を選び、MAFFTとFastTreeで探索用のタンパク質系統樹を作ります。これらの樹は枝長の比較に使います。枝支持値を使う検証は別途行います。参照上限は `--tree-max-refs`、両配列のカバレッジは `--tree-min-coverage` で調整できます。

`branch_distances/index.html` に散布図、`orf_status.tsv` に全ORFの処理状況が出ます。各遺伝子のページに一次判定を表示し、利用可能な系統樹は判定を問わず散布図の下に掲載します。樹は別ページでも開くことができ、Newickもダウンロードできます。

条件を満たす参照が2種あれば、クエリを含む3配列で遺伝子樹を作ります。3葉の樹で比較できるのは枝長で、無根樹の内部枝を比較するには4葉以上必要です。遺伝子樹が作れないORFでも、GTDB宿主樹に載った相互ベストヒットの一致率が1件あれば、**BLASTP p-distance** から宿主樹距離と `1 − アミノ酸一致率` の散布図を開けます。`run` と `analyze` では `gene_phylogenies/` 以下に作図結果を置きます。

有効な参照点が0件のORFでも、クエリ配列があれば **Branch lengths** から散布図を開けます。横軸・縦軸ともに0の位置にクエリ自身を示し、参照ヒットが0件だったことを明記します。

メインレポートと枝長比較の遺伝子一覧では、**Rows per page** から10・20・50・100・1,000件を選べます。初期表示は20件です。遺伝子名、ORF ID、注釈で全件を検索でき、**Previous**、**Next**、ページ番号で移動できます。

両方の一覧で、列見出しのすぐ下に列ごとの絞り込み欄があります。**Prediction** ではHGT・Orthologous・Unknownの各グループに加え、**HGT (limited support)** や **Orthologous (narrow margin)** などの個別ラベルも選べます。**Flags** では個々のフラグを1つ選び、そのフラグを持つ遺伝子だけを表示します。`(none)` はフラグのない遺伝子です。数値の列には `0.15`、`>=0.15`、`<0`、`0.1-0.3` のように条件を入力します。文字の列は部分一致です。`=値` で完全一致、`!値` で除外、`=` だけで空欄の遺伝子を表示します。複数の欄と検索欄は同時に適用されます。**Clear filters** ですべての条件を解除します。表の上の **Sort by** で列を選び、**High → low** または **Low → high** で並べ替えます。数値の列は数値順です。メインレポートでは正規化ビットスコアの近縁側・遠縁側をそれぞれ選べます。列見出しを押しても同じ並べ替えになり、同じ見出しをもう一度押すと順序を反転します。ORF IDや遺伝子名を押すと、下のゲノム図がその遺伝子の前後1 kbに拡大されます。画面は表の位置のまま動かず、押した行は色付きで示されます。

`--query-dna` または `--genbank` を指定すると、遺伝子表に見直し用の列が加わります。**Nearest IS / phage** と **Nearest tRNA** は同じコンティグ上の最寄りの可動因子遺伝子・tRNA遺伝子までの距離（bp）、**HGT calls within ±5 genes** は前後5遺伝子にある他のHGT判定の数です。**Gene GC**、**ΔGC**、**ΔGC3** は遺伝子自身のGC含量と全CDS平均との差（ポイント）、**CAI** はリボソームタンパク質遺伝子を基準にしたコドン適応度です。ゲノム図のスライディングウィンドウのGC・ジヌクレオチド偏差とは別に、遺伝子単位の値として `orf_scores.tsv` にも保存されます。判定には使いません。枝長比較の一覧には作図できた遺伝子が含まれ、判定は元のORFスコア表の `inheritance_call` を使います。散布図と系統樹のページの先頭には、判定に応じて **HGT candidate**、**Ortholog candidate**、**Unknown (unresolved)** の見出しを色付きで表示し、limited support などの補足を添えます。

### 機能エンリッチメント解析

eggNOG-mapperの注釈を渡すと、メインレポートの遺伝子表の下に **Functional enrichment** が加わります。`--eggnog-annotations` に既存の `.emapper.annotations` を指定するか、`--eggnog-data-dir` にeggNOGデータベースのディレクトリを指定して、クエリタンパク質に対してeggNOG-mapper（DIAMONDモード）を実行します。`--go-obo` に `go-basic.obo` を渡すとGO用語に名前が付き、生物学的過程・分子機能・細胞構成要素に分かれます。`--term-names` にはKEGG REST の `list/pathway`、`list/module`、`list/ko` の出力など、ID と名前の2列のTSVを繰り返し指定できます。

```bash
HGT_Finder analyze ... --eggnog-data-dir ~/eggNOGmapperDB --go-obo go-basic.obo --term-names kegg_pathways.tsv --term-names kegg_modules.tsv
```

解析対象は、HGT判定全体、通常判定のHGT、高信頼のHGT（暫定条件として、通常判定のうちORFスコアが閾値の2倍以上、ヒット品質が基準を満たし、50%再検索を使っていないもの）、limited supportのHGT、比較用のOrthologousとUnknown、そして表の検索・絞り込みで選んだ遺伝子です。データベースはGO（3分類）、KEGG pathway・module・orthology、COGカテゴリ、Pfam、CAZyから選べます。同じデータベースで注釈のある遺伝子全体を背景に、片側Fisher正確確率検定を行います。背景で指定の件数範囲（既定では3〜500遺伝子）に入る全用語を、選択した遺伝子集合での出現が0件の場合も含めてBenjamini–Hochberg法で補正します。計算はブラウザ内で行い、検定した全用語をTSVで保存できます。表には **COG category**、**eggNOG name**、**KEGG KO** の列も加わります。

HTMLレポートと各図の操作画面は英語です。メインレポートの左端の **Prediction** 列に一次判定を表示し、判定と遺伝子名の検索を組み合わせて絞り込めます。品質・支持条件を満たし、近縁ヒットが `--min-close-species` 以上の遺伝子では、正のORFスコアが `--threshold` 以上なら **HGT**、ORFスコアが0以下で近縁側の最高ビットスコアが遠縁側を上回る場合は **Orthologous** とします。**Orthologous** は垂直遺伝と整合するヒット分布を表します。判定はORF単位で、領域の移動平均や枝長図の強調点とは別の値です。`orf_scores.tsv` では `inheritance_call` として確認できます。

全体の最上位ヒットが近縁群で、品質条件を満たす場合は **Orthologous** と判定できます。遠縁ヒットがある場合、通常の追加判定では近縁の最上位が遠縁の最高値を正規化ビットスコアで0.02より大きく上回ることが条件です。相互ベストヒットモードでは、通常判定が保留で、この差が正で0.02以下の僅差でも **Orthologous (narrow margin)** として採用します。順位による判定では近縁の最上位1件を使います。**Same-genus hit species** と **Other-genus hit species** は、各群で有効なヒットが得られた異なる種の数です。

50%カバレッジで再検索した相互ベストヒットの場合は、近縁の最上位ヒットで、アライメントされた部分のアミノ酸一致率が80%以上なら **Orthologous (low coverage)** と判定できます。差はすべての遠縁ヒットの最高値を基準とします。低カバレッジと僅差の両方に該当する場合は併記し、どちらも **Orthologous** の絞り込みに含めます。ORFスコアと候補領域の計算には通常の品質条件を用います。

遠縁分類群の最小支持種数は通常のHGT判定の条件です。すべての遠縁分類群がこの条件を下回っても、近縁側の支持種数と品質条件を満たし、全体の最上位ヒットが近縁側にあり、遠縁側の最高値が近縁中央値以下であれば **Orthologous** と判定します。この場合も近縁・遠縁の正規化値を表に示し、`sparse_distal_support` を記録します。この比較はHGT候補領域の移動平均から除きます。

通常の判定で保留になった遺伝子は、相互ベストヒットの最上位が遠縁側にあれば **HGT (limited support)** として候補に含めます。遠縁側の支持が1種でも、近縁と遠縁の最高ビットスコアが同点でも適用します。50%カバレッジで再検索したヒットも対象です。表の **Flags** と遺伝子別ページに、同点、最上位の遠縁分類群内の支持が1種、50%再検索のうち該当する条件が表示されます。`orf_scores.tsv` の `hgt_support` には `limited` を記録します。ORFスコアと候補領域は通常のスコア基準で計算します。

80アミノ酸以下のタンパク質では、各属の代表を最高ビットスコアの相互ベストヒットで選び、上位10属（10位の同点を含む）を比較します。このうち5属以上かつ80%以上で、アミノ酸一致率が97%以上、両配列のカバレッジが90%以上なら、最上位ヒットだけでは系統を区別しにくいため **Unknown** とし、表と遺伝子別ページに理由を表示します。

### IS・トランスポゾン・ファージの注釈

`run` または `analyze` に `--genomad-db` を指定すると、クエリゲノムに対してISEScan、MobileElementFinder、geNomadを実行します。GenBankを使わない場合は、元のゲノム配列を `--query-dna` で指定します。実行ファイルの場所は `--isescan`、`--mefinder`、`--genomad` で指定できます。geNomadのデータベースは `genomad download-database .` で取得できます。[ISEScan](https://github.com/xiezhq/ISEScan) · [MobileElementFinder](https://pypi.org/project/MobileElementFinder/) · [geNomad](https://portal.nersc.gov/genomad/quickstart.html)

~~~sh
HGT_Finder annotate-mobile --query-dna query.gbk --genes run/input/genes.tsv --genomad-db genomad_db --threads 8 --out mobile
~~~

単独実行した結果は `run` または `analyze` の `--mobile-tool-results mobile/raw` で、同じゲノムに対するレポートに取り込めます。座標は1始まりで両端を含み、各候補と50%以上重なるCDSにラベルを付けます。**IS / transposon** は予測されたISやトランスポゾンを示し、入力アノテーションのトランスポザーゼは別の表記で表示します。**Phage evidence** はプロファージ領域、ウイルスと分類されたコンティグ、またはウイルスの特徴を強く示すマーカーです。領域との重複はゲノム上の位置関係を示します。これらのラベルはORFスコアとは独立です。座標、根拠、全遺伝子のラベルをそれぞれ `mobile_regions.tsv`、`mobile_overlaps.tsv`、`orf_mobile_annotations.tsv` で確認できます。

### ゲノム座標・GC含量・2塩基組成

メインレポートのORF IDまたは遺伝子名を選ぶと、遺伝子本体と前後1 kbを同じゲノム座標で拡大します。円環コンティグの原点をまたぐCDSは、GenBankの注釈に従って原点の前後を続けて表示します。クエリ塩基配列を取得できる場合は、一次選別スコアの下にGC含量と隣り合う2塩基の組成のずれを表示します。`run --genbank` はGenBank内の配列を使います。`analyze` や `run --query-faa` では、座標に対応するFASTAまたはGenBankを `--query-dna` で渡します。

塩基組成は既定で1,000 bp窓を250 bpずつずらして計算します。窓幅は500、1,000、5,000、10,000 bpから選べます。窓の値は中央の座標に表示し、ACGTが90%未満の窓は欠測扱いです。GCの灰色帯は同じコンティグ・窓幅での2.5〜97.5パーセンタイルです。2塩基のずれは、逆相補鎖を合わせた相対頻度について、同じコンティグ全体との差の絶対値を16通りで平均したものです。破線は同じ窓幅での95パーセンタイルです。帯と破線は40窓以上ある場合に表示します。重なりのある窓を使うため、これらは組成の偏りを探すための記述統計です。[ジヌクレオチド相対頻度によるゲノム組成の比較](https://pmc.ncbi.nlm.nih.gov/articles/PMC45535/)

### 保存済みの遺伝子樹を可視化する

`run` または `analyze` に `--phylogeny-dir` を渡すと、対応するORFの散布図を既定で作成します。メインレポートの各ORFにある「枝長比較」から開けます。系統樹はNewickで用意します。

~~~text
trees/
  orf_1/
    host.nwk
    gene.nwk
    tips.tsv
  orf_2/
    host.nwk
    gene.nwk
    tips.tsv
~~~

横軸は宿主樹、縦軸は遺伝子樹のパトリスティック距離です。両方の樹にある共通の末端を使い、クエリから各参照までの枝長を足します。宿主樹を共通化する場合は `--host-tree` を指定します。以前の解析で用いた `full.host.nwk` と `full.fasttree.nwk` も読み込めます。

**Y-axis** の **BLASTP p-distance** は、元のBLASTPまたはDIAMOND blastpのアラインメントから `(100 − pident) / 100` を表示します。多重置換の補正を行わない距離です。アミノ酸一致率の値がある参照を使い、近似線は選択した距離で計算します。図と点のデータはその表示で保存できます。

`tips.tsv` は `tip_id`、`genome_id`、`gtdb_taxonomy`、`role`、`bitscore`、`pident` のタブ区切り表です。必須列は `tip_id` です。`role` の `query` でクエリを指定できます。すべての樹で同じクエリ末端名を使う場合は `--query-tip` でも指定できます。以前の `a`、`genome`、`taxonomy`、`subject`、`bits`、`identity` 形式にも対応し、`subject` がORF IDと一致する行をクエリとして扱います。分類表を外部に置く場合は、`--taxonomy` で `genome_id` に対応するGTDB分類を補えます。

保存済みの樹だけで可視化することもできます。

~~~sh
HGT_Finder branch-distances --phylogeny-dir trees --scores run/orf_scores.tsv --out distance_plots
~~~

既定では樹が揃った全ORFを読み込みます。対象を指定する場合は `--orf-id` を繰り返します。クエリ自身を除き、同属を含む共通参照から遺伝子樹上の距離が最短の点を丸囲みします。同距離は末端IDの昇順で選びます。`--focus orf_1=tip_A` で初期の注目点を指定できます。

遺伝子樹があるORFは **Branch lengths** を開くと散布図の下に遺伝子樹が表示されます。**Color by** で散布図と遺伝子樹の分類階級を一緒に切り替えられます。子孫が同じ分類群に属する枝には散布図と同じ色を使い、複数の分類群を含む枝は灰色で示します。一覧の **Gene tree** から樹へ移動でき、樹を別ページで開くと元のNewickファイルをダウンロードできます。保存済みの樹から作図する場合は `--scores` で判定、遺伝子名、産物名を読み込めます。

オフラインの `index.html` では、色分けを属・科などに変更し、参照分類群や横軸の表示範囲を絞れます。縦軸は遺伝子距離、観測値と近似値との差、観測値と近似値の比を切り替えられます。表示中の図はSVG、点と距離はTSVで保存できます。

散布図の凡例には、丸で囲んだ参照の分類群と、表示範囲内でビットスコアが最高の参照を含む分類群を優先して最大12分類群を表示します。ビットスコアが最高の分類群は太字で表示します。

近似線は原点を通り、傾きには注目点を除いた参照の「遺伝子距離 ÷ 宿主距離」の中央値を使います。正の宿主距離を持つ比較点が3件以上あるときに表示し、実測範囲外は破線で示します。同属の参照を持たない遺伝子の比較にも使えます。近似からのずれは探索の指標で、候補の評価には樹の支持やオルソログの対応も必要です。

## ORFごとの分類群別ヒット分布（0.1.3追加）

各ORFについて、**横軸がbit score、縦軸がGTDB参照種数のヒストグラム**を、選択した分類群ごとに色分けして重ねます。各参照種の最良ヒットを1回ずつ数え、門・綱・目・科・属を切り替えられます。比較したい分類群をチェックリストから個別に選べます。全分類群・全階級で共通の区間幅と横軸範囲を使い、重ね描きでは縦軸も共通です。分類群ごとのパネル表示にも切り替えられ、その場合は縦軸の範囲がパネルごとに異なります。ビン数は画面で1–200に変更できます（初期値30）。区間は下端を含み上端を含まず、最終区間のみ上端も含みます。

![LKSZ1のnifHについて、宿主SynechocystisとHalomicronemaを選択したヒット分布。横軸はbit score、縦軸は参照種数。](docs/images/LKSZ1_nifH_hit_distribution.svg)

nifH（`LKSZ1_00287`）には20,692参照種の有効ヒットがあります。宿主属Synechocystisは12種、中央値140.5 bit、最大500 bit。図で比較しているHalomicronemaは12種、中央値506 bitです。JAYKGU01は2種、中央値529.5 bitです。Geitlerinemaの542 bitは1種だけの支持なので、少数の強いヒットも区別して確認できます。

[操作できる分布の例](docs/examples/LKSZ1/hit_distributions/)にはnifH・nifK・nifDと比較用ORF、計5 ORF／33,388参照種を収録しています。ダウンロードして`index.html`を開いてください。公開サンキーとレポートの対象ORF IDからも開けます。古いSQLiteの例では一致率・E-valueが未保存なので、各ヒットの品質は未取得として表示し、推定で補いません。

### 保存済みの解析から生成する

```sh
HGT_Finder distribution \
  --run-dir runs/query_genus \
  --orf-id LKSZ1_00287 \
  --orf-id LKSZ1_00279 \
  --out runs/nif_hit_distributions
```

ORF IDを繰り返して選択できます。全ORFを生成する場合は`--orf-id`の代わりに`--all-orfs`を指定します。ORFごとの個別HTMLを出力し、検索もHGTスコア再計算も行いません。分布は中央値だけのTSVから復元できないため、解析時の`species_hits.sqlite`が必要です。

新しいSQLiteにはゲノム番号と分類の対応を保存するので、元の分類TSVを移動しても使えます。0.1.0以前のSQLiteには`--taxonomy /path/to/original/taxonomy.tsv`を渡せます。元の分類表とハッシュを照合します。古い非標準タンパク質IDには`--subject-map`も指定できます。元のDBは読み取り専用で開きます。

### run／analyzeと同時に生成する

サンキープロットとヒストグラムは独立した追加出力です。どちらか一方、または両方を選べます。ヒストグラムの追加後も、従来のサンキーの出力・分類階級切り替え・絞り込み・SVG保存を維持しています。

| 出したい図 | `run`／`analyze`に追加するオプション |
|---|---|
| サンキーのみ | `--sankey` |
| ヒストグラムのみ（選んだORF） | `--distribution-orf ORF_ID`（複数指定可） |
| 両方 | `--sankey --distribution-orf ORF_ID` |

全ORFのヒストグラムを出す場合は、`--distribution-orf ORF_ID`の代わりに`--hit-distributions`を使います。保存済みの解析に対しても、`sankey`と`distribution`を個別に実行できます。

`--distribution-orf ORF_ID`を付ければ、指定ORFの分布とレポート／サンキーからのリンクも作成します。複数指定できます。`--hit-distributions`のみを指定すると全ORFを生成します。出力容量はORF数と参照種数に応じて増えるため、必要なORFを選んで生成することもできます。

```sh
HGT_Finder run \
  --genbank /path/to/query.gbk \
  --db /path/to/gtdb_db/proteins.dmnd \
  --taxonomy /path/to/gtdb_db/taxonomy.tsv \
  --query-genome GCF_040436315.1 \
  --threads 32 --sankey \
  --distribution-orf LKSZ1_00287 \
  --out runs/query_with_distributions
```

初期表示は宿主群を含む12分類群で、他群は中央値の高い順です。チェックリストには全分類群があり、初期表示に含まれない群も検索して追加できます。例えば「属」→「宿主のみ」でSynechocystisを残し、Halomicronemaを検索してチェックすると、その2属のヒット分布だけを比較できます。宿主群も解除できます。選択内容は階級ごとに保持し、品質フィルターや表示形式を変えても保持します。自動選択する分類群数を変えた後は「上位Nを選択」を押してください。非表示の群数・参照種数も明示します。表示する分類群内の参照種を間引く処理は行わず、全分類群のデータはTSVにも保存します。

初期状態は品質が低いヒットも含む全有効ヒットの分布です。品質下限は0.5です。「品質下限以上のみ」にチェックすると、未取得も除外し、表示中のヒットから度数・中央値・支持数を再計算します。この絞り込みは図だけに作用し、元のHGTスコア・候補領域を変えません。選択した分類群のSVG保存、表示中の区間別度数TSV保存、全参照種・全5階層の集計TSV出力も利用できます。

## 出力

| ファイル | 内容 |
|---|---|
| `report.html` | 座標範囲を選べるスコアグラフ、ORF・候補領域一覧 |
| `orf_scores.tsv` | 全ORFのスコア、移動平均、品質、支持数、評価可否 |
| `regions.tsv` | window閾値以上が連続する候補領域 |
| `taxon_summaries.tsv` | ORF・分類群別の中央値と支持種数 |
| `run.json` | 設定、入力ハッシュ、検索条件、件数 |
| `species_hits.sqlite` | 種単位の集計用ディスクストア |
| `sankey.html` | 5階層を切り替えられるオフライン図（`--sankey`） |
| `sankey_orfs_<rank>.tsv` | 階層ごとの分類・支持・品質情報 |
| `contig_taxonomy_<rank>.tsv` | 階層ごとのcontig集計 |
| `hit_distributions/index.html` | 生成したORFの分布ページ一覧 |
| `hit_distributions/orf_*.html` | 分類群別ヒストグラム・支持数と5階層切り替え |
| `hit_distributions/orf_*_hits.tsv` | 各参照種の最良ヒットと品質指標 |
| `hit_distributions/orf_*_summary.tsv` | 全5階層の分布集計（品質で絞る前） |
| `gene_phylogenies/branch_distances/index.html` | 全ORFの遺伝子樹を作る場合の枝長比較 |
| `gene_phylogenies/orf_status.tsv` | 全ORFの作図状況と、作図できなかった場合の理由 |

生ヒットはgzip、種単位の集計はSQLiteに保存し、生ヒット全体をRAMへ載せません。`raw_orf_score`は品質条件適用前のスコアです。`top_hit_*`、`donor_top_hit_quality`、`quality_status`に根拠を記録します。

## 検索モードと高速化

`run`／`search`の`--sensitivity`でDIAMONDのモードを指定できます。感度の維持を優先し、既定値は`very-sensitive`とします。高速モードでは強いヒットも欠落したため、速度だけを理由に既定値を下げません。`sensitive`との一致は下記の小規模パネルで確認しましたが、フルGTDBでの同等性は未検証です。`faster`、`fast`、`default`、`mid-sensitive`、`sensitive`、`more-sensitive`、`very-sensitive`、`ultra-sensitive`を選べます。`default`はDIAMONDの感度フラグを省略する指定で、HGT_Finderの既定値とは別です。サーバーのDIAMOND 2.1.9で`faster`と`fast`の存在を確認しました。

```sh
HGT_Finder run \
  --genbank /path/to/query.gbk \
  --db /path/to/gtdb_db/proteins.dmnd \
  --taxonomy /path/to/gtdb_db/taxonomy.tsv \
  --query-genome GCF_040436315.1 \
  --sensitivity fast --threads 32 --sankey \
  --distribution-orf LKSZ1_00287 --out runs/query_fast
```

高速モードも`--max-target-seqs 0`、E-value、一致率・両coverageの出力、品質下限0.5を維持します。ただし感度モードは探索中のヒットの発見に影響し、検索後の品質フィルターとは別です。強いヒットをすべて保ったまま弱いヒットだけを除く保証はありません。モードはヒットのJSONと`run.json`に記録します。

[公式説明](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options#sensitivity-modes)では`fast`は主に一致率90%超、DIAMONDの`default`は60%超、`sensitive`は40%超のヒット向けです。これは検索設計の目安で、厳密な一致率の足切りではありません。`ultra-sensitive`は高感度のモードです。`--iterate`は低感度で有意なヒットを見つけたORFを高感度で検索し直さないため、分類群ごとの多数のヒット分布を比較する本ツールには採用していません。

### LKSZ1の小規模パネルでの予備比較

**フルGTDBのベンチマークではありません。** 18ゲノム・86,577タンパク質の既存比較パネル（独自の分類ラベル）にLKSZ1全3,306 ORFを検索しました。DIAMOND 2.2.1、Mac、6スレッド、品質下限0.5、件数上限なし、モードごとに1回の順次実行です。キャッシュは制御していません。DB構築を除き、run全体は自己比較・集計・サンキー出力を含みます。

| モード | 検索時間（秒） | run全体（秒） | 従来の強いヒットが品質下限未満／未検出になったORF | nif範囲のORFスコアが変わった数 |
|---|---:|---:|---:|---:|
| faster | 1.322 | 2.692 | 169 / 2,250 | 14 / 27 |
| fast | 1.668 | 3.495 | 13 / 2,250 | 9 / 27 |
| default | 2.665 | 4.867 | 1 / 2,250 | 2 / 27 |
| sensitive | 8.796 | 12.751 | 0 / 2,250 | 0 / 27 |
| very-sensitive（比較基準） | 9.860 | 13.926 | 0 / 2,250 | 0 / 27 |

「強い」は基準runの最高ヒットが品質0.5以上だったORFです。nif範囲はcontig_1:291513–313504の27 ORFで、スコア差は未評価への変化または数値差（許容誤差1e-9）を数えています。`sensitive`はこのパネルでは強い最高ヒットのタンパク質IDとnif範囲のスコアを保ちましたが、フルGTDBや他ゲノムでの同等性は未検証です。例えば`default`でも、一致率71.4%・品質0.622だったORFのヒットが未検出になりました。高速モードを一律の既定値には変更していません。[比較結果JSON](docs/benchmarks/LKSZ1_search_modes_pilot.json)

## フルGTDB R232での実測

LKSZ1全3,306 ORF、GTDB R232全199,923代表ゲノム・618,638,921タンパク質、DIAMOND 2.1.9、Threadripper 3990X、32スレッド、very-sensitive、E-value 1e-10、件数上限なし、外付けHDD上での1回の実測です。OSキャッシュは消去していません。

| 処理 | 実測時間 |
|---|---:|
| ORF抽出 | 0.257秒 |
| 全参照DB検索・ヒット出力 | 4時間28分59.428秒 |
| 自己比較 | 1.198秒 |
| ヒット集計・スコア計算・出力 | 4時間47分49.804秒 |
| Python起動を含むrun全体 | 9時間16分50.933秒 |

DB構築は別途2時間10分16.420秒です。生ヒット681,631,761件、最大プロセスRSS85.379 GiBでした。この値は同時に動く全プロセスの合計メモリではありません。

**上記は2026-10-09の品質条件追加前の実測です。** 品質下限0.5を加えた現行版のフル解析時間としては測り直していません。公開サンキー例は保存済み最高ヒットの品質監査と分類表示の更新によるものです。元の83候補領域とnifを含む33 ORFのcandidate_7は再計算していません。

実測スクリプトは`scripts/benchmark_run.py`です。DB構築を除き、Pythonの起動を含めたrun時間を測定します。

```sh
python scripts/benchmark_run.py --expected-genomes 199923 -- \
  --genbank /path/to/query.gbk \
  --db /path/to/full_db/proteins.dmnd \
  --taxonomy /path/to/full_db/taxonomy.tsv \
  --query-genome GCF_040436315.1 \
  --threads 32 --sankey --out runs/measured
```

## 検証と制限

```sh
python -m unittest discover -s tests -v
```

35件のPythonテストで、種単位の重複除去、SQLiteとメモリ集計の一致、近縁範囲、未検出、window境界、品質0.5の境界、監査照合、品質下限変更時の分類復元、種別点の復元、中央値、旧SQLite対応、レポートからのリンクを確認しています。公開HTMLはNodeで5階層の票数保存、分布集計とPythonの一致、生成されたクリックハンドラー、絞り込み、保存名、JavaScript構文を検証しています。実ブラウザーのレイアウトと操作は未検証です。

スコアは類似性に基づく候補探索用です。遺伝子樹の枝長比較では、逆検索でも元のORFを指す相同配列を使います。HGTの評価には遺伝子樹の分岐と支持、パラログ、遺伝子近傍の確認も必要です。

参考：[GTDB R232代表ゲノム配布](https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/)、[DIAMOND公式コマンド説明](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options)、[WAAFLE](https://github.com/biobakery/waafle)。
