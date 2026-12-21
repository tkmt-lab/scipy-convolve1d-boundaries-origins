# 有限畳み込みの引用と適用範囲

この付録は従来の46項目の出典について、版・箇所、支える主張と仮定、適用外の範囲、確認した資料の深さを並べる。数値の例は[技術メモ](../PAPER.md)と[算術の付録](../proofs/ARITHMETIC.md)・[算術の表](../proofs/arithmetic.tsv)の同じ入力に対応する。

## 構成・証明

対象は SciPy 1.17.0 と 1.18.1 の NumPy/CPU 経路の ndimage.convolve1d。周期 N、実 binary64 入出力、奇数核長 2m+1、原点 0 とする。タップ j の標本は x[(i+m−j) mod N]。元の核 w による有理数の積和を D、原典の分岐が採用する核 H(w) による同じ和を S とする。対称・反対称の枝は中心積から始め、距離 d=m,…,1 の順に標本の和・差、右係数との積、累積加算を行う。一般枝は w[0]x[i+m] から始め、j=2m,…,1 の順に残りの積を足す。

命題（十分条件）：固定した版・入力・座標で、この順の全演算が binary64 で厳密に表せるなら、返値は S に等しい。初期値から各段へ帰納すれば、各段の演算値は真の値に等しい。逆向き（返値＝S ならば全演算が厳密）は成り立たず、下の rounding-cancels が反例である。D への置き換えにはさらに係数選択の影響を調べる必要がある。

空でない適用例は保存された片端核の測定にある。二版×6入力×3座標の36座標すべてで全演算が厳密で、返値は S に等しい（36/36）。そのうち8座標では S が D と異なり、差の原因は係数選択である。全1核の二例は全演算が厳密でないため、この命題の適用例ではない。

## Attack

境界例として全1核の二例を各演算まで追う。finite-rounding は全演算が厳密でない入力で返値が S から1ずれる（丸め誤差の残留）。rounding-cancels は丸めが二回起きても返値が S に戻る（相殺）。後者は「返値＝S ⇒ 全演算が厳密」という必要条件の読みに対する最小の反例である。片端核の二向きは、全演算が厳密でも D≠S となる例で、無条件の D＝S の読みを退ける。

## 全1核で切り分ける二つの丸め

一次元の周期境界、原点0、binary64 の入出力。M = 2⁵³。座標は0から数える。保存返値は同じ版・引数・座標の公開 API の値で、1.18.1 でこの二入力を呼び出した保存記録は0件（欠測）。同版の再演列は固定原典の演算順から計算した値で、実測ではない。

| 入力 | SciPy | 座標 | x | w | D | S | binary64 再演 | 保存返値 | 全演算が厳密 | 再演＝S |
|---|---|---:|---|---|---:|---:|---:|---:|---|---|
| finite-rounding | 1.17.0 | 1 | (1,-9007199254740992,9007199254740992) | (1,1,1) | 1 | 1 | 0x0.0p+0 | 0x0.0p+0 | いいえ | いいえ |
| finite-rounding | 1.18.1 | 1 | (1,-9007199254740992,9007199254740992) | (1,1,1) | 1 | 1 | 0x0.0p+0 | 欠測 | いいえ | いいえ |
| rounding-cancels | 1.17.0 | 0 | (0,1,-1,-9007199254740992,9007199254740992) | (1,1,1,1,1) | 0 | 0 | 0x0.0p+0 | 0x0.0p+0 | いいえ | はい |
| rounding-cancels | 1.18.1 | 0 | (0,1,-1,-9007199254740992,9007199254740992) | (1,1,1,1,1) | 0 | 0 | 0x0.0p+0 | 欠測 | いいえ | はい |

1.17.0 の保存環境は Linux x86_64、NumPy 2.3.5。0x0.0p+0 は正のゼロ。「再演＝S」は binary64 再演の値と S の比較で、実測ではない。

各演算（両版で同じ演算順）。丸め誤差は「丸め後 − 丸め前」。厳密経路は丸めを一切しない値。

| 入力 | 座標 | 段 | 距離 | 演算 | 左 | 右 | 厳密経路 | 丸め前 | 丸め後 | 丸め誤差 |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| finite-rounding | 1 | 0 | 0 | center_product | -9007199254740992 | 1 | -9007199254740992 | -9007199254740992 | -9007199254740992 | 0 |
| finite-rounding | 1 | 1 | 1 | pair_sum | 1 | 9007199254740992 | 9007199254740993 | 9007199254740993 | 9007199254740992 | -1 |
| finite-rounding | 1 | 2 | 1 | product | 9007199254740992 | 1 | 9007199254740993 | 9007199254740992 | 9007199254740992 | 0 |
| finite-rounding | 1 | 3 | 1 | accumulate | -9007199254740992 | 9007199254740992 | 1 | 0 | 0 | 0 |
| rounding-cancels | 0 | 0 | 0 | center_product | 0 | 1 | 0 | 0 | 0 | 0 |
| rounding-cancels | 0 | 1 | 2 | pair_sum | -9007199254740992 | -1 | -9007199254740993 | -9007199254740993 | -9007199254740992 | 1 |
| rounding-cancels | 0 | 2 | 2 | product | -9007199254740992 | 1 | -9007199254740993 | -9007199254740992 | -9007199254740992 | 0 |
| rounding-cancels | 0 | 3 | 2 | accumulate | 0 | -9007199254740992 | -9007199254740993 | -9007199254740992 | -9007199254740992 | 0 |
| rounding-cancels | 0 | 4 | 1 | pair_sum | 9007199254740992 | 1 | 9007199254740993 | 9007199254740993 | 9007199254740992 | -1 |
| rounding-cancels | 0 | 5 | 1 | product | 9007199254740992 | 1 | 9007199254740993 | 9007199254740992 | 9007199254740992 | 0 |
| rounding-cancels | 0 | 6 | 1 | accumulate | -9007199254740992 | 9007199254740992 | 0 | 0 | 0 | 0 |

## #2166 の単係数除去と一次元の対の置換

x=(0,2⁵²,0)、wrap、原点0。片端核は先頭 (2⁻ᵈ,0,0) と末尾 (0,0,2⁻ᵈ)。一次元の対規則は差の検査を先に行い、通れば右係数で対を置き換える。0.9.0 の列はその原典から導いた予測で、0.9.0 を実行した値ではない。d=52 の二行の予測は既存の原典読取りに記録があり、d=51・53 の四行は同じ規則を今回あてはめた導出である。#2166 の多次元経路は |wⱼ| > 2⁻⁵² の係数だけを個別に残す（同じく原典からの予測）。右二列は指定二版の一次元 API の保存実測。

| 向き | d | 定義 D | 一次元の枝 | 0.9.0 原典予測（一次元の対規則） | #2166 の多次元単係数規則 | 1.17.0 実測 | 1.18.1 実測 |
|---|---:|---|---|---|---|---|---|
| 先頭 | 51 | (2,0,0) | 一般 | (2,0,0) | (2,0,0) | (2,0,0) | (2,0,0) |
| 先頭 | 52 | (1,0,0) | 対称 | (0,0,0) | (0,0,0) | (0,0,0) | (0,0,0) |
| 先頭 | 53 | (1/2,0,0) | 対称 | (0,0,0) | (0,0,0) | (0,0,0) | (0,0,0) |
| 末尾 | 51 | (0,0,2) | 一般 | (0,0,2) | (0,0,2) | (0,0,2) | (0,0,2) |
| 末尾 | 52 | (0,0,1) | 対称 | (1,0,1) | (0,0,0) | (1,0,1) | (1,0,1) |
| 末尾 | 53 | (0,0,1/2) | 対称 | (1/2,0,1/2) | (0,0,0) | (1/2,0,1/2) | (1/2,0,1/2) |

d=52 の末尾核で座標0に現れる 1 は、どの係数も残さない単係数規則からは得られない。両向きの差を説明するのは対の置換で、二版の実測と一致する。調査した資料の範囲では、両向きを直接扱う訂正は特定されていない。

## 古典文献と版固有の観測

| 出典 | 数学の対象 | 文献が支える式 | 版固有の観測との関係 |
|---|---|---|---|
| smith-fir | 有限和 | 元の係数による有限個の積和 yᵢ=Σⱼwⱼ E(i+k−j) | 1.17.0 の指定小整数族で五境界の定義和と全成分一致（15,120 ベクトル） |
| gray-circulant | 巡回転置 | 巡回行列の成分 c[(t−i) mod n]、転置で変位の符号が反転 | 1.17.0 で wrap の反転核・対応原点による転置 672 行列対。1.17.0 の近対称の片端核では単位応答の転置不一致が指数51・52・53で0/9・6/9・6/9（1.18.1 は未測定） |
| getreuer-boundary | 半標本鏡映（reflect） | 端を重ねる半標本鏡映・零埋め・端値複製（§2.2 の三例） | 格子点鏡映 mirror と非零 cval は対象外。閾値 2⁻⁵² の役割は別文脈 |
| strang-mirror | 格子点鏡映（mirror） | 格子点で折り返す三点行列の対角相似で対称化 | 1.17.0 で mirror の指定対称核 30 行列が対角重み付き内積で自己随伴。近対称核は対象外 |

文献は実数の厳密な作用素を支える。分岐・閾値・丸めを含む返値は版ごとの原典と測定で別に根拠づける。karp-cover は集合被覆という問題名と書誌の範囲で引き、この制約族の計算量や頁番号の根拠にはしない。

## 資料の区分

| 区分 | 件数 | 意味 |
|---|---:|---|
| 手元の原文 | 2 | 保存された測定の原記録を全体として照合した |
| 指紋付き抜粋 | 40 | 原文の指紋・版とともに保存した読取り記録・抜粋を照合した |
| 書誌のみ | 1 | 書誌と問題名のみ。原文・頁は未確認 |
| 未確認 | 3 | 出典は特定したが、原文の本文を指紋で固定した記録がない |

## 実装・公開文書・測定

### scipy-doc-117

**対応する命題**　finite.sum mode.projection origin.projection

SciPy 開発チーム『SciPy v1.17.0 Manual』(2026)。[convolve1d](https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.ndimage.convolve1d.html)、[convolve](https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.ndimage.convolve.html#notes)。

**版・タグ**　1.17.0

**該当箇所**　1D Parameters の mode・origin（HTML 530–566 行）、N-D Notes の中心と和（591–595 行）。

**資料の区分**　指紋付き抜粋。HTML は読取り記録と指紋。インストール済みの同版原典 _ni_docstrings.py 37–73 行と _filters.py 1420–1426 行を照合。

**支える主張と仮定**　1D の五つの延長と N-D の定義和 Σⱼ Iᵢ₊ₖ₋ⱼ Wⱼ。reflect は端を重ねる半標本鏡映、mirror は端の格子点で折り返す鏡映。

**適用外・注意**　一軸に限り延長した信号を入れる。公開引数 o に対する中心 k=⌊m/2⌋+o は核反転・原点変換で決まる。有限族の一致と観測座標による識別は別に検査する。

### scipy-doc-118

**対応する命題**　finite.sum kernel.branch

SciPy 開発チーム『SciPy v1.18.1 User Guide』(2026)。[Multidimensional image processing](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/tutorial/ndimage.rst#L77-L94)、[convolve, Notes](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/scipy/ndimage/_filters.py#L1423-L1429)。

**版・タグ**　1.18.1（revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　ndimage.rst 77–94、140–161、192–205 行。convolve.__doc__ 82 行、_filters.py 1423–1429 行。

**資料の区分**　指紋付き抜粋。配布版から保存した docstring の抜粋で wrap と式を確認。原稿の箇所は版固定の読取り記録。

**支える主張と仮定**　指定軸・中心・周期延長を与え、N-D Notes の読取りは i+k−j。固定した出力 i に対して o を 1 増やすと、畳み込みが読む標本は右へ一つ移る。

**適用外・注意**　2026-12-04 の取得記録では版付き HTML 3 ページが 404。版なし HTML が指した 1.18.0 はこの版の根拠に含めない。原稿の式から binary64 加算順は決まらない。

### scipy-090-1d

**対応する命題**　kernel.branch

SciPy 開発チーム『SciPy 0.9.0』(2011)。[filters.convolve1d](https://github.com/scipy/scipy/blob/89763337877c0f63fd26e4175edeba1b8e663a25/scipy/ndimage/filters.py#L152-L156)、[NI_Correlate1D](https://github.com/scipy/scipy/blob/89763337877c0f63fd26e4175edeba1b8e663a25/scipy/ndimage/src/ni_filters.c#L49-L117)。

**版・タグ**　0.9.0（revision 89763337877c0f63fd26e4175edeba1b8e663a25）

**該当箇所**　filters.py 118–129、152–156 行。ni_filters.c 57・65 行（比較）、103・110 行（対の積和）。

**資料の区分**　指紋付き抜粋。0.9.0 の行別読取りとファイル指紋の保存記録。原典本文の再取得と旧版の実行は未実施。

**支える主張と仮定**　核を逆順にして相関へ渡す。奇数長で全対の差が ε=2⁻⁵² 以下なら対称、そこで落ちた時だけ全対の和を検査する。C の負側が API 順の右係数に当たる。

**適用外・注意**　x=(0,2⁵²,0)、wrap、o=0。先頭のみ ε なら定義 (1,0,0) に対し予測 (0,0,0)、末尾のみ ε なら定義 (0,0,1) に対し予測 (1,0,1)。この二組の旧版値はソースの予測。

### scipy-090-nd

**対応する命題**　kernel.branch

SciPy 開発チーム『SciPy 0.9.0』(2011)。[NI_Correlate](https://github.com/scipy/scipy/blob/89763337877c0f63fd26e4175edeba1b8e663a25/scipy/ndimage/src/ni_filters.c#L177)。

**版・タグ**　0.9.0（revision 89763337877c0f63fd26e4175edeba1b8e663a25）

**該当箇所**　ni_filters.c 177 行。N-D correlate がタップを残す条件。

**資料の区分**　指紋付き抜粋。保存コメントに引用された比較式、同版 C の行別読取りと指紋。

**支える主張と仮定**　各係数について fabs(pw[j]) > DBL_EPSILON を課す。等号の片端核とその反転のいずれも残るタップは 0 個。

**適用外・注意**　この判定が直接与えるのは選択されたタップ集合。0.9.0 の空集合での API 返値は未測定。1D の末尾核で増える座標 0 の値 1 を、この選択からは得られない。

### scipy-1d-117

**対応する命題**　kernel.branch periodic.alias periodic.sign fixed.cells

SciPy 開発チーム『SciPy 1.17.0』(2026)。[convolve1d → correlate1d](https://github.com/scipy/scipy/blob/8c75ae75176236f233824e9a0483c26a69e6dfec/scipy/ndimage/_filters.py#L645-L653)、[NI_Correlate1D](https://github.com/scipy/scipy/blob/8c75ae75176236f233824e9a0483c26a69e6dfec/scipy/ndimage/src/ni_filters.c#L49-L123)。

**版・タグ**　1.17.0（revision 8c75ae75176236f233824e9a0483c26a69e6dfec）

**該当箇所**　_filters.py 598–612、645–653 行。nd_image.c 177–192 行。ni_filters.c 49–71、74–89、99–123 行。

**資料の区分**　指紋付き抜粋。インストール済み Python 原典の本文と指紋、C の比較式・乗算式の保存抜粋と版別行表。

**支える主張と仮定**　convolve1d は係数を逆順にし、原点 o を奇数長では −o、偶数長では −o−1 として correlate1d に渡す。実係数は連続した float64 となる。奇数核では中心を除き、中心に近い対から順に binary64 の差の絶対値が ε=2⁻⁵² 以下か調べる。全対が通れば対称枝を選ぶ。失敗した場合だけ同じ順に和の絶対値を比較し、全対が通れば反対称枝を選ぶ。棄却条件は厳密な > なので等号は通り、両候補が通るときは対称枝を採る。利用者向きの係数 (L,R) は順に (R,R)、(−R,R) となり、一般枝と偶数長では元の対を保つ。

**適用外・注意**　CPU の実 binary64 入出力を仮定する。対称・反対称枝は中心積から始め、外側の対から標本の和・差を作り、反転後の負側の係数 R を掛けて足す。D を元の係数の有理数和、S を採用係数の有理数和とする。この順で S を評価する全中間演算が厳密なら返値は S に等しい。これは十分条件で、個々の座標での一致から中間演算の厳密性は導けない。片端核では係数選択だけで D と S に差が生じる。 全1核の二例にはこの版の保存返値がある。

### scipy-cpu-117

**対応する命題**　kernel.branch periodic.sign fixed.cells

SciPy 開発チームの [SciPy 1.17.0 配布版](https://pypi.org/project/scipy/1.17.0/) (2026) を使った convolve1d 測定。

**版・タグ**　1.17.0

**該当箇所**　軸 0、NumPy 2.3.5、Linux x86_64 CPU、binary64 入出力。x=(0,2⁵²,0)、wrap、o=0、d=51,52,53 の両端核。

**資料の区分**　手元の原文。版別の保存実測。各呼出しの revision・実引数・座標別返値、原点 0 の六組を照合。

**支える主張と仮定**　ε=2⁻⁵² とし d=52。先頭核 (ε,0,0) の実測は (0,0,0)、末尾核 (0,0,ε) は (1,0,1)。定義値との差は座標 0 で −1 と +1。d=51 は定義どおり、d=53 の同じ座標の差は −1/2 と +1/2。 別の入力 x=(M,M,−M), M=2⁵³, w=(ε,ε/2,2ε) では、原点 0、wrap の座標 0 で定義値 −1 に対し返値 +1。

**適用外・注意**　分岐名は係数比較から導いた。版を識別できるのは配布版とロード記録で、この例の二版の返値は等しい。複素数、別の dtype・バックエンド、別ビルドは未照合。

### scipy-1d-118

**対応する命題**　kernel.branch periodic.alias periodic.sign fixed.cells

SciPy 開発チーム『SciPy 1.18.1』(2026)。[convolve1d → correlate1d](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/scipy/ndimage/_filters.py#L645-L653)、[NI_Correlate1D](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/scipy/ndimage/src/ni_filters.c#L49-L123)。

**版・タグ**　1.18.1（revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　_filters.py 598–612、645–653 行。nd_image.c 177–192 行。ni_filters.c 49–71、74–89、99–123 行。

**資料の区分**　指紋付き抜粋。Python は版別の読取り記録と指紋、C は比較式・乗算式の保存抜粋と版別行表。

**支える主張と仮定**　convolve1d は係数を逆順にし、原点 o を奇数長では −o、偶数長では −o−1 として correlate1d に渡す。実係数は連続した float64 となる。奇数核では中心を除き、中心に近い対から順に binary64 の差の絶対値が ε=2⁻⁵² 以下か調べる。全対が通れば対称枝を選ぶ。失敗した場合だけ同じ順に和の絶対値を比較し、全対が通れば反対称枝を選ぶ。棄却条件は厳密な > なので等号は通り、両候補が通るときは対称枝を採る。利用者向きの係数 (L,R) は順に (R,R)、(−R,R) となり、一般枝と偶数長では元の対を保つ。

**適用外・注意**　CPU の実 binary64 入出力を仮定する。対称・反対称枝は中心積から始め、外側の対から標本の和・差を作り、反転後の負側の係数 R を掛けて足す。D を元の係数の有理数和、S を採用係数の有理数和とする。この順で S を評価する全中間演算が厳密なら返値は S に等しい。これは十分条件で、個々の座標での一致から中間演算の厳密性は導けない。片端核では係数選択だけで D と S に差が生じる。 全1核の二例のこの版の返値は欠測。演算順から値を再演できる。

### scipy-cpu-118

**対応する命題**　kernel.branch periodic.sign fixed.cells

SciPy 開発チームの [SciPy 1.18.1 配布版](https://pypi.org/project/scipy/1.18.1/) (2026) を使った convolve1d 測定。

**版・タグ**　1.18.1

**該当箇所**　軸 0、NumPy 2.3.5、Linux x86_64 CPU、binary64 入出力。x=(0,2⁵²,0)、wrap、o=0、d=51,52,53 の両端核。

**資料の区分**　手元の原文。版別の保存実測。各呼出しの revision・実引数・座標別返値、原点 0 の六組を照合。

**支える主張と仮定**　ε=2⁻⁵² とし d=52。先頭核 (ε,0,0) の実測は (0,0,0)、末尾核 (0,0,ε) は (1,0,1)。定義値との差は座標 0 で −1 と +1。d=51 は定義どおり、d=53 の同じ座標の差は −1/2 と +1/2。 別の入力 x=(M,M,−M), M=2⁵³, w=(ε,ε/2,2ε) では、原点 0、wrap の座標 0 で定義値 −1 に対し返値 +1。

**適用外・注意**　分岐名は係数比較から導いた。版を識別できるのは配布版とロード記録で、この例の二版の返値は等しい。複素数、別の dtype・バックエンド、別ビルドは未照合。

### scipy-nd-117-118

**対応する命題**　kernel.branch

SciPy 開発チーム『SciPy』(2026)。[1.17.0 NI_Correlate](https://github.com/scipy/scipy/blob/8c75ae75176236f233824e9a0483c26a69e6dfec/scipy/ndimage/src/ni_filters.c#L180-L212)、[1.18.1 NI_Correlate](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/scipy/ndimage/src/ni_filters.c#L180-L212)。

**版・タグ**　1.17.0・1.18.1（revision 8c75ae75176236f233824e9a0483c26a69e6dfec）

**該当箇所**　N-D convolve の _filters.py が相関に渡す部分は 1.17.0 の 1269–1302、1494–1495 行と 1.18.1 の 1272–1305、1497–1498 行。C のタップ選択は両版とも 188–205 行。

**資料の区分**　指紋付き抜粋。固定版の読取り記録、選択式の抜粋。二つの片端核の N-D 実測値は保存された照合報告の記載による。

**支える主張と仮定**　一次元配列を N-D convolve に渡しても、各係数を個別に選ぶ。wrap、x=(0,2⁵²,0)、o=0 の等号の両端核では、二版の N-D 実測はともに全零。

**適用外・注意**　同じ配列・モードを convolve1d に渡した末尾核で座標 0 に現れる 1 が、API 入口を区別する。N-D の数値はこの入力への報告に限る。

### scipy-history

**対応する命題**　kernel.branch

SciPy 開発チーム『SciPy』[2006 年の NI_Correlate1D](https://github.com/scipy/scipy/blob/9474505c7a290f1b7864b34077bd781e510af32f/Lib/nd_image/Src/ni_filters.c#L49)、[2007 年の移動後](https://github.com/scipy/scipy/blob/2224a4b9f2d2ad4605d5098c10da9351c002c266/scipy/ndimage/src/ni_filters.c#L49)。

**版・タグ**　2006・2007 の履歴（revision 9474505c7a290f1b7864b34077bd781e510af32f）

**該当箇所**　2006-03-10 および 2007-08-21 の C 57、65、103、110 行。

**資料の区分**　指紋付き抜粋。固定履歴の調査記録と抽出した四つの式。各旧版バイナリでの測定は未確認。

**支える主張と仮定**　標準パッケージ取込み時点のソースと移動後のパスに、鏡像対の判定と片側の係数を使う二つの積和が記録される。

**適用外・注意**　0.7.2・0.19.1・1.10.1 にも静的な確認記録がある。連続する全版・全実行経路の性質、初出と導入意図は要確認。

## 数学文献

### smith-fir

**対応する命題**　finite.sum

Julius O. Smith III, *Introduction to Digital Filters*, “Convolution Representation of FIR Filters”。版番号のない配信版。刊年要確認、2026-12-04 取得記録。当時の式3行（LF、末尾 LF）の SHA-256 `99fd22f97f98a4900a9fb867a932db79616497a1f4336a21f9c7430d08602c61`。[原典](https://www.dsprelated.com/freebooks/filters/Convolution_Representation_FIR_Filters.html#eq:fir)

**版・タグ**　版番号なしの配信版、2026-12-04 取得

**該当箇所**　“Convolution Representation of FIR Filters”, `eq:fir`。2026-12-04 の一方の取得で TeX は L217–219、別の応答ではアンカー周辺が L365–381。

**資料の区分**　指紋付き抜粋。式の同定・代入記録。配信本文の現物は未照合。

**支える主張と仮定**　過去の信号値と有限個の係数の積和。

**適用外・注意**　上限を m−1、係数を wⱼ、入力を延長列 E、評価時刻を i+k とすると yᵢ=Σⱼwⱼ E(i+k−j)。合法中心 k=⌊m/2⌋+o と各延長は API から与える。特定の浮動小数返値には版別測定を要する。

### gray-circulant

**対応する命題**　wrap.transpose periodic.alias

Robert M. Gray, *Toeplitz and Circulant Matrices: A Review*。2006 年、著者配布 PDF（取得版 SHA-256 `21e62dd4e75419e0ad7c6402827d765a20b1ca4ccdc319cee35f6b12c49e20ca`）。[DOI](https://doi.org/10.1561/0100000006)・[照合記録にある PDF](https://ee.stanford.edu/~gray/toeplitz.pdf)

**版・タグ**　2006

**該当箇所**　§3 印刷 p.31（PDF p.39）式 (3.1) と成分表示、印刷 p.34（PDF p.42）式 (3.12)・定理3.1（対角化）

**資料の区分**　指紋付き抜粋。式・頁と PDF 指紋の読取り記録。著者 PDF の現物は未照合。

**支える主張と仮定**　行 i・列 t の成分 c[(t−i) mod n] を転置すると変位の符号が反転する。

**適用外・注意**　実係数と周期延長で c[r] に k−j≡r の係数をすべて足す。逆核の中心 k′=m−1−k なので o′ は奇数長で −o、偶数長で −o−1。同じ剰余に入る差の和がすべて零なら全信号で厳密作用が一致し、必要性は単位入力から従う。係数の分岐・丸め後の作用は別途調べる。

### getreuer-boundary

**対応する命題**　finite.sum mirror.weight kernel.branch

Pascal Getreuer, “A Survey of Gaussian Convolution Algorithms”。IPOL 3 (2013), 286–310、掲載版 PDF（取得版 SHA-256 `a39b255a3d4ffac5d258809bf2efa9cf009a913220e731bed74e19e0b3aa9cd7`）。[DOI](https://doi.org/10.5201/ipol.2013.87)・[照合記録にある PDF](https://www.ipol.im/pub/art/2013/87/article.pdf)

**版・タグ**　2013

**該当箇所**　印刷 p.288（PDF p.3）§2 式 (7)、Remark 1 脚注3。印刷 p.290（PDF p.5）§2.2

**資料の区分**　指紋付き抜粋。式・脚注・頁と PDF 指紋の読取り記録。掲載 PDF の現物は未照合。

**支える主張と仮定**　式 (7) は全整数にわたる離散 Gaussian の畳み込み。零埋め、端値の複製、半標本鏡映は SciPy の constant(cval=0)、nearest、reflect に対応する。

**適用外・注意**　脚注3の 2⁻⁵² は 1 の次の binary64 数までの間隔で、Gaussian の正規化和 S を 1 と区別する文脈。周期境界の片端核で対の係数差を評価する閾値・等号・代表側は 1D 実装から読む。任意の非零 cval や格子点中心 mirror はこの §2.2 の三例の外にある。

### strang-mirror

**対応する命題**　mirror.weight

Gilbert Strang, “The Discrete Cosine Transform”。SIAM Review 41 (1999), 135–147、著者版 PDF（取得版 SHA-256 `eaae6184cab0e6a98e386cbea711a9cc16d36f4955a7f2cd880259f099018135`）。[DOI](https://doi.org/10.1137/S0036144598336745)・[照合記録にある PDF](https://math.mit.edu/~gs/papers/dct.pdf)

**版・タグ**　1999

**該当箇所**　著者版 p.9 §3 の meshpoint / midpoint、pp.10–11 §4 の DCT-I 三点行列 A₁ と対角相似変換

**資料の区分**　指紋付き抜粋。三点行列・相似変換の画像読取り記録と頁別の記録を照合。著者 PDF の現物は未照合。

**支える主張と仮定**　格子点で折り返した三点二階差分の端行の非対角成分は −2。D₁ の端を √2、内点を 1 とすると D₁⁻¹A₁D₁ は対称。

**適用外・注意**　n≥2、中央原点、奇数長の厳密に対称な実核を仮定する。周期 2(n−1) の折返しで端を1回、内点を2回数える。左右 r 点シフトの和は三点の和の多項式なので、D=2D₁⁻² に対しこの対称核の行列 A で DA=AᵀD が従う。n=2 は D=I。近対称核への置き換えは含まない。

### karp-cover

**対応する命題**　mode.projection origin.projection

Richard M. Karp, “Reducibility Among Combinatorial Problems”。1972、DOI 10.1007/978-1-4684-2001-2_9。[原典](https://doi.org/10.1007/978-1-4684-2001-2_9)

**版・タグ**　1972

**該当箇所**　問題表の SET COVERING（頁・原文は要確認）

**資料の区分**　書誌のみ。書誌と問題名のみ。原文抜粋・頁の確認は保留。

**支える主張と仮定**　集合被覆の決定問題（予算 q 個以内の候補部分集合で対象を覆えるか）を指す書誌。

**適用外・注意**　既知の入力で全長出力が異なる候補対を宇宙 U とし、座標 i が区別する対の集合を Cᵢ とする。保存集合 S が全長分割を保つ ⇔ 各対が一度以上区別される ⇔ ⋃ᵢ∈S Cᵢ=U。必要な最少数と同率解は実際の出力から決まる。Karp の結果をこの制約族の計算量や最少値の証拠に使わない。予算 q を与える決定形は S の要素数が q 以下という条件を課す。

### smith-phase

**対応する命題**　kernel.branch

Julius O. Smith III, *Introduction to Digital Filters*, [Symmetric Linear-Phase Filters](https://www.dsprelated.com/freebooks/filters/Symmetric_Linear_Phase_Filters.html)・[Antisymmetric Linear-Phase Filters](https://www.dsprelated.com/freebooks/filters/Antisymmetric_Linear_Phase_Filters.html)。版番号・刊年未確認の HTML、2026-12-04 の取得記録

**版・タグ**　版番号なしの配信版、2026-12-04 取得

**該当箇所**　対称節の取得 HTML L193–204、反対称節 L190–203

**資料の区分**　未確認。両節の取得記録と式への代入を照合。HTML 本文未確認。

**支える主張と仮定**　鏡像対が厳密に等しければ係数をくくって標本の和を使え、符号が反対なら差を使える。

**適用外・注意**　ε=2⁻⁵² として (−ε/2,0,ε/2) は厳密に反対称だが、実装の差の検査では等号で対称枝が先に通る。教科書から実装の許容差や検査順は決まらない。

### smith-dft

**対応する命題**　periodic.alias

Julius O. Smith III, *Mathematics of the DFT*, [Convolution](https://www.dsprelated.com/freebooks/mdft/Convolution.html)・[Convolution Theorem](https://www.dsprelated.com/freebooks/mdft/Convolution_Theorem.html)。版番号・刊年未確認の HTML、2026-12-04 の取得記録

**版・タグ**　版番号なしの配信版、2026-12-04 取得

**該当箇所**　定義の取得 HTML L205–218、定理 L193–224

**資料の区分**　未確認。両節の取得記録と定理への代入を照合。HTML 本文未確認。

**支える主張と仮定**　長さ n の周期列を厳密に畳み込むと、その離散 Fourier 変換は二列の変換の成分ごとの積になる。

**適用外・注意**　同じ剰余のタップを足せば、指定核と置換核それぞれの周期列が定まる。両出力の差の変換は信号の変換と周期係数差の変換の積。実装が同じ順序で丸めることは仮定していない。

## 関連報告と版履歴

### scipy-issue-2166

**対応する命題**　kernel.branch

SciPy [#2166](https://github.com/scipy/scipy/issues/2166)（微小な Gaussian 係数の脱落、2023-12-19 更新版）

**版・タグ**　2023-12-19 更新版

**該当箇所**　本文 L1–7、本文 SHA-256 先頭 e4908f71b1e9

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　有限の広い Gaussian を明点一つに重ねた SciPy 0.9 の N-D `ndimage.correlate` で非零出力領域が縮んだとする2012年の報告。

**適用外・注意**　0.10 への言及は投稿者の推測。先頭タップが消える現象は整合するが、末尾タップを反対側にも使う 1D の座標増加は説明しない。

### scipy-comment-17027776

**対応する命題**　kernel.branch

SciPy [#2166 コメント 17027776](https://github.com/scipy/scipy/issues/2166#issuecomment-17027776)（コメント 17027776、2013-04-25 更新版）

**版・タグ**　2013-04-25 更新版

**該当箇所**　コメント L1–30、本文 SHA-256 先頭 138f6bf06a66

**資料の区分**　指紋付き抜粋。保存された判定式の抜粋とコメント読取り記録

**支える主張と仮定**　`NI_Correlate` は `fabs(pw[j]) > DBL_EPSILON` の係数を個別に採る。ε=2⁻⁵² とすると、長さ3で端だけが ε の核は両向きとも選択数0。

**適用外・注意**　周期3、中央原点、x=(0,2⁵²,0) では、1D の座標0が先頭核で 1→0、末尾核で 0→1。二版の N-D では両核とも全零。規格化案は両核を ε で割り、返値に ε を掛ければこの例で定義和を回復する。

### scipy-issue-4580

**対応する命題**　finite.sum kernel.branch

SciPy [#4580](https://github.com/scipy/scipy/issues/4580)（二次元畳み込みの原点、2015-11-15 更新版）

**版・タグ**　2015-11-15 更新版

**該当箇所**　本文 L1–23、本文 SHA-256 先頭 018845142680

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　5×5 の全1核とインパルスで原点を中央からずらしたときの位置を比較。

**適用外・注意**　全1核は反転しても同一。非対称な片端核でどちらの係数を採るかは決まらない。

### scipy-pr-5389

**対応する命題**　finite.sum kernel.branch

SciPy [#5389](https://github.com/scipy/scipy/pull/5389)（畳み込みの添字の文書訂正、2015-11-15 更新版）

**版・タグ**　2015-11-15 更新版

**該当箇所**　本文 L1–3、本文 SHA-256 先頭 f26157c67ccf、[scipy/ndimage/filters.py L604–612,620–628](https://github.com/scipy/scipy/blob/71c0f0e50e3dd8d048c7366e26ffbaa3fc137222/scipy/ndimage/filters.py#L604)

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　定義和の読取り添字を i+j−k から i+k−j に訂正。

**適用外・注意**　一軸、m=3・o=0・x=(0,2⁵²,0)・端に ε なら定義和の非零座標は先頭核で0、末尾核で2。実装の対判定は別に要る。

### scipy-issue-822

**対応する命題**　finite.sum kernel.branch

SciPy [#822](https://github.com/scipy/scipy/issues/822)（原点の範囲外入力、2018-05-14 更新版）

**版・タグ**　2018-05-14 更新版

**該当箇所**　本文 L1–7、本文 SHA-256 先頭 426f9c7ca19a

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　長さ3の `correlate` に o=2 を渡す例が扱われる。

**適用外・注意**　本稿の片端核は o=0 で、報告した入力条件の外にある。

### scipy-pr-8817

**対応する命題**　finite.sum kernel.branch

SciPy [#8817](https://github.com/scipy/scipy/pull/8817)（合法原点の検査、2018-05-20 更新版）

**版・タグ**　2018-05-20 更新版

**該当箇所**　本文 L1–9、本文 SHA-256 先頭 a55135c15200、[scipy/ndimage/filters.py L51–53,86–95](https://github.com/scipy/scipy/blob/f259d9d560a5a3d0dda003d47e604b0f87709e6f/scipy/ndimage/filters.py#L51)

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　`_invalid_origin` の修正で、整数原点の範囲を −⌊m/2⌋ ≤ o ≤ ⌊(m−1)/2⌋ と検査する。

**適用外・注意**　長さ3では −1,0,1 を許す。合格した核の左右の採用はこの検査からは決まらない。

### scipy-issue-23978

**対応する命題**　finite.sum kernel.branch

SciPy [#23978](https://github.com/scipy/scipy/issues/23978)（N-D `convolve` の核中心、2025-11-12 更新版）

**版・タグ**　2025-11-12 更新版

**該当箇所**　本文 L1–19、本文 SHA-256 先頭 5b73a1b8a403

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　中心 k を ⌈(m−1)/2⌉+o とする提案。正整数 m で ⌊m/2⌋+o に等しい。

**適用外・注意**　m=3,o=0 で k=1。式は理想的な出力位置に使え、対を比較する実装の分岐は追加条件。

### scipy-pr-23991

**対応する命題**　finite.sum kernel.branch

SciPy [#23991](https://github.com/scipy/scipy/pull/23991)（原点と中心の文書案、2026-11-14 更新版）

**版・タグ**　2026-11-14 更新版

**該当箇所**　本文 L1–11、本文 SHA-256 先頭 bd9a402367eb、[scipy/ndimage/_filters.py L1432–1437](https://github.com/scipy/scipy/blob/089b0c1e6a3683e2c1c6e2f2ef5290921240d609/scipy/ndimage/_filters.py#L1432)

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　提案本文の ⌈m/2⌉−1 と提案版の ⌈(m−1)/2⌉+o は m=4,o=0 で順に1と2。

**適用外・注意**　m=3,o=0 だけを見ると両方1で誤読に気付けない。提案版の式とリリース済み実装との対応は個別に確かめる。

### scipy-pr-14342

**対応する命題**　kernel.branch

SciPy [#14342](https://github.com/scipy/scipy/pull/14342)（偶数窓 Savitzky–Golay 係数、2021-12-05 更新版）

**版・タグ**　2021-12-05 更新版

**該当箇所**　本文 L16–30、本文 SHA-256 先頭 0f85293f2e63、[scipy/signal/_savitzky_golay.py L107,109](https://github.com/scipy/scipy/blob/93a22fd053c13071646b429cd271e92ee0509738/scipy/signal/_savitzky_golay.py#L107)

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　`savgol_coeffs` は既定の評価点を偶数窓で半標本ずらす。1.8.0 の変更。

**適用外・注意**　指定の3タップを直接渡す `convolve1d` はこの係数計算を通らない。

### scipy-issue-24512

**対応する命題**　kernel.branch

SciPy [#24512](https://github.com/scipy/scipy/issues/24512)（偶数窓の二次列、2026-04-27 更新版）

**版・タグ**　2026-04-27 更新版

**該当箇所**　本文 L1–34、本文 SHA-256 先頭 4eb63dcdd506

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　SciPy 1.15.2 の `savgol_filter` で長さ20の二次列、次数2、窓4と5を比較。

**適用外・注意**　半標本ずれが問題になる偶数窓は奇数核の対判定に入らない。本文実読範囲は二記録が共通に挙げる L1–34 に限る。

### scipy-pr-24513

**対応する命題**　kernel.branch

SciPy [#24513](https://github.com/scipy/scipy/pull/24513)（偶数窓についての文書案、2026-04-30 更新版）

**版・タグ**　2026-04-30 更新版

**該当箇所**　本文 L1–5、本文 SHA-256 先頭 b78316f4e8cc

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　偶数窓を扱う #24512 への文書注記案。

**適用外・注意**　任意に与えた奇数核における対判定の等号・採用側は射程外。

### scipy-pr-25070

**対応する命題**　kernel.branch

SciPy [#25070](https://github.com/scipy/scipy/pull/25070)（偶数窓と大きな窓の係数計算案、2026-05-15 更新版）

**版・タグ**　2026-05-15 更新版

**該当箇所**　本文 L7–29、本文 SHA-256 先頭 34f755f0b337

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　1.17.1 の偶数窓4の誤差と、高次数・大きな窓の係数生成を扱う。

**適用外・注意**　係数を指定した長さ3の証人ではどちらの論点も計算に入らない。

### scipy-issue-25133

**対応する命題**　kernel.branch

SciPy [#25133](https://github.com/scipy/scipy/issues/25133)（大きな窓での最小二乗、2026-05-13 更新版）

**版・タグ**　2026-05-13 更新版

**該当箇所**　本文 L1–10,19–32,44–47、本文 SHA-256 先頭 ea169e10fea2

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　1.13.1 と1.17.1 の `savgol` で打切り条件と生成係数を比較。

**適用外・注意**　本稿の片端核には最小二乗で推定する係数がない。

### scipy-pr-25134

**対応する命題**　kernel.branch

SciPy [#25134](https://github.com/scipy/scipy/pull/25134)（Savitzky–Golay の打切り修正、2026-05-24 更新版）

**版・タグ**　2026-05-24 更新版

**該当箇所**　本文 L1–7、本文 SHA-256 先頭 d390201aa90e

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　1.18.0 で最小二乗の相対打切りを n·eps から eps に戻した。

**適用外・注意**　この ε は特異値の相対打切りに使う。1D の鏡像タップの絶対差は別の比較量。

### scipy-pr-12767

**対応する命題**　kernel.branch

SciPy [#12767](https://github.com/scipy/scipy/pull/12767)（スプライン補間の境界、2021-07-08 更新版）

**版・タグ**　2021-07-08 更新版

**該当箇所**　本文 L24,33–37,42,52、本文 SHA-256 先頭 7151ccc33e16

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　補間での reflect、wrap、grid-wrap と延長した配列を扱う。

**適用外・注意**　x=(2,7,11,19) の座標 −1 で、フィルタ wrap は19、零次補間 wrap は11、grid-wrap は19。指定1Dフィルタの周期は信号長。

### scipy-pr-25591

**対応する命題**　kernel.branch

SciPy [#25591](https://github.com/scipy/scipy/pull/25591)（`correlate1d` の性能測定、2026-10-10 更新版）

**版・タグ**　2026-10-10 更新版

**該当箇所**　本文 L1–15、本文 SHA-256 先頭 9e1bc36ed29d、[benchmarks/benchmarks/ndimage_filters.py L180–190](https://github.com/scipy/scipy/blob/03f6a048f81f03375110c731a791000fd1dfb74e/benchmarks/benchmarks/ndimage_filters.py#L180)

**資料の区分**　指紋付き抜粋。二次記録（本文の読取り位置・要旨・指紋）

**支える主張と仮定**　提案された ASV ベンチマークは固定乱数から核を作り、所要時間を測る。

**適用外・注意**　鏡像対を等号に固定した両向きの期待座標を含まない。正誤の比較には使えない。

### scipy-notes-0-17-0

**対応する命題**　finite.sum kernel.branch

SciPy developers, SciPy [0.17.0](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/release/0.17.0-notes.rst) Release Notes（2026年照合、1.18.1 タグ所収版）

**版・タグ**　0.17.0 の Release Notes（1.18.1 の tree、revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　L369,596（全672行）

**資料の区分**　指紋付き抜粋。二次記録（指定ファイルの行と指紋）

**支える主張と仮定**　#4580 と #5389 の掲載。原点と定義和の文書訂正。

**適用外・注意**　収録された変更の対象を限定できる。1D の片端核を両向きに比較した実測を得るには実行記録が要る。

### scipy-notes-1-2-0

**対応する命題**　finite.sum kernel.branch

SciPy developers, SciPy [1.2.0](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/release/1.2.0-notes.rst) Release Notes（2026年照合、1.18.1 タグ所収版）

**版・タグ**　1.2.0 の Release Notes（1.18.1 の tree、revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　L514（全710行）

**資料の区分**　指紋付き抜粋。二次記録（指定ファイルの行と指紋）

**支える主張と仮定**　#8817 の掲載。合法原点の境界。

**適用外・注意**　収録された変更の対象を限定できる。1D の片端核を両向きに比較した実測を得るには実行記録が要る。

### scipy-notes-1-6-0

**対応する命題**　kernel.branch

SciPy developers, SciPy [1.6.0](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/release/1.6.0-notes.rst) Release Notes（2026年照合、1.18.1 タグ所収版）

**版・タグ**　1.6.0 の Release Notes（1.18.1 の tree、revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　L803（全943行）

**資料の区分**　指紋付き抜粋。二次記録（指定ファイルの行と指紋）

**支える主張と仮定**　#12767 の掲載。スプライン補間境界。

**適用外・注意**　収録された変更の対象を限定できる。1D の片端核を両向きに比較した実測を得るには実行記録が要る。

### scipy-notes-1-8-0

**対応する命題**　kernel.branch

SciPy developers, SciPy [1.8.0](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/release/1.8.0-notes.rst) Release Notes（2026年照合、1.18.1 タグ所収版）

**版・タグ**　1.8.0 の Release Notes（1.18.1 の tree、revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　L111,492,669（全967行）

**資料の区分**　指紋付き抜粋。二次記録（指定ファイルの行と指紋）

**支える主張と仮定**　Savitzky–Golay の偶数窓対応と #13898・#14342。

**適用外・注意**　収録された変更の対象を限定できる。1D の片端核を両向きに比較した実測を得るには実行記録が要る。

### scipy-notes-1-17-0

**対応する命題**　kernel.branch

SciPy developers, SciPy [1.17.0](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/release/1.17.0-notes.rst) Release Notes（2026年照合、1.18.1 タグ所収版）

**版・タグ**　1.17.0 の Release Notes（1.18.1 の tree、revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　L980（全1225行）

**資料の区分**　指紋付き抜粋。二次記録（指定ファイルの行と指紋）

**支える主張と仮定**　#23662 は Savitzky–Golay の Array API 対応。

**適用外・注意**　収録された変更の対象を限定できる。1D の片端核を両向きに比較した実測を得るには実行記録が要る。

### scipy-notes-1-17-1

**対応する命題**　kernel.branch

SciPy developers, SciPy [1.17.1](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/release/1.17.1-notes.rst) Release Notes（2026年照合、1.18.1 タグ所収版）

**版・タグ**　1.17.1 の Release Notes（1.18.1 の tree、revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　L1–90 を票番号・関数名・DBL_EPSILON 等で検索

**資料の区分**　指紋付き抜粋。二次記録（指定ファイルの行と指紋）

**支える主張と仮定**　該当語・票なし。

**適用外・注意**　この語での検索結果から全変更や全版の挙動は決まらない。

### scipy-notes-1-18-0

**対応する命題**　kernel.branch

SciPy developers, SciPy [1.18.0](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/release/1.18.0-notes.rst) Release Notes（2026年照合、1.18.1 タグ所収版）

**版・タグ**　1.18.0 の Release Notes（1.18.1 の tree、revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　L113,552,1029（全1069行）

**資料の区分**　指紋付き抜粋。二次記録（指定ファイルの行と指紋）

**支える主張と仮定**　#25133・#25134 は最小二乗の rcond。

**適用外・注意**　収録された変更の対象を限定できる。1D の片端核を両向きに比較した実測を得るには実行記録が要る。

### scipy-notes-1-18-1

**対応する命題**　kernel.branch

SciPy developers, SciPy [1.18.1](https://github.com/scipy/scipy/blob/e4e854eaa8f18d807cd3496028e257e36caa93cc/doc/source/release/1.18.1-notes.rst) Release Notes（2026年照合、1.18.1 タグ所収版）

**版・タグ**　1.18.1 の Release Notes（revision e4e854eaa8f18d807cd3496028e257e36caa93cc）

**該当箇所**　L1–88 を票番号・関数名・DBL_EPSILON 等で検索

**資料の区分**　指紋付き抜粋。二次記録（指定ファイルの行と指紋）

**支える主張と仮定**　該当語・票なし。

**適用外・注意**　この語での検索結果から全変更や全版の挙動は決まらない。

### cubokit-pr-39

**対応する命題**　kernel.branch

EMSuite, [CuboKit PR #39](https://github.com/EMSuite/CuboKit/pull/39)（Gaussian の対の加算順、2026-10-29 更新版、SciPy 1.18.1 参照）

**版・タグ**　2026-10-29 更新版

**該当箇所**　PR 本文 L4–12、[SciPyKernels.swift](https://github.com/EMSuite/CuboKit/blob/164b3e603df8b3fe016d683d883ef8f0c79e6931/Sources/CuboCore/SciPyKernels.swift#L103) の correlateSymmetric L102–117

**資料の区分**　指紋付き抜粋。二次記録（固定した PR 本文・ソースの行、係数の添字と指紋）

**支える主張と仮定**　通常は Gaussian の対称核。中心から外へ足す実装と外から内へ足す実装で2D Gaussian 分類で最大相対差 8.5×10⁻¹⁶ を報告。対ごとに左係数を使う。

**適用外・注意**　反転済みの片端核を内部式に代入すれば、h=ε の先頭・末尾は全零と (1,0,1)。h=2ε でも複製するが、SciPy は一般和へ移る。これは公開入口での実測ではない。

### cubic-pr-64

**対応する命題**　kernel.branch

cubic 開発者, [cubic PR #64](https://github.com/alxndrkalinin/cubic/pull/64)（CUDA spot filter、2026-12-01 更新版、参照 SciPy の版は不明）

**版・タグ**　2026-12-01 更新版

**該当箇所**　PR 本文 L7–13,21–34,42–44、[aics_workflows.py](https://github.com/alxndrkalinin/cubic/blob/2934502d82a087f29d23cf600f58fdf3ac0da048/cubic/segmentation/aics_workflows.py#L955) の CUDA の対和 L955–997、呼出し L1002–1036

**資料の区分**　指紋付き抜粋。二次記録（固定した PR 本文・ソースの行、係数の添字と指紋）

**支える主張と仮定**　通常は Gaussian 0・2階係数と reflect 境界。タップ別の和と対の和で実データの判定が 1 ボクセル変わったとする報告。

**適用外・注意**　両端0の指定 x では半径1の reflect と wrap が読む外部値は等しく、内部式への代入で h=ε の両向きを再現する。一般信号や h=2ε ではこの同一視は使えない。

### scipy-pr-23631

**対応する命題**　finite.sum kernel.branch

SciPy [PR #23631](https://github.com/scipy/scipy/pull/23631)（補間の wrap 図、1.18.0 Release Notes に収録、2026年照合）

**版・タグ**　1.18.0 Release Notes に収録

**該当箇所**　PR 差分 L6–21、1.18.0 Release Notes L570

**資料の区分**　指紋付き抜粋。二次記録（差分・原応答の指紋、補間の数値例）

**支える主張と仮定**　補間では wrap の重なる端の扱いがあり、周期 n のフィルタと読む位置が違う。

**適用外・注意**　本稿で絶対差を検査する `NI_Correlate1D` のフィルタ係数を修正した記録には使えない。

### librosa-delta

**対応する命題**　kernel.branch

librosa 開発者, [`librosa.feature.delta`](https://github.com/librosa/librosa/blob/af8c839fb15317fa2712ea66e7a22da6a9267b32/librosa/feature/utils.py#L106-L125)（0.11.0、2026年照合）と SciPy 開発者, [`savgol_filter`](https://github.com/scipy/scipy/blob/8c75ae75176236f233824e9a0483c26a69e6dfec/scipy/signal/_savitzky_golay.py#L365-L381)（1.17.0）

**版・タグ**　0.11.0・1.17.0（revision af8c839fb15317fa2712ea66e7a22da6a9267b32）

**該当箇所**　`delta` L17–30,106–125、`savgol_filter` 1.17.0 L365–381・1.18.1 L385–389

**資料の区分**　指紋付き抜粋。二次記録（版固定ソースの行・呼出しと指紋）

**支える主張と仮定**　`delta` は奇数幅を検査して `savgol_filter` に委譲する。既定の interp では係数を生成し、constant 畳み込みの端を多項式で上書きする。

**適用外・注意**　与えた片端核を下流が生成する条件と実信号の特徴量への影響は未確認。

### search-scope

**対応する命題**　kernel.branch

SciPy [issue・PR 索引](https://github.com/scipy/scipy/issues?q=%22NI_Correlate1D%22)（2026-12-04 UTC の探索記録）

**版・タグ**　2026-12-04 の照会

**該当箇所**　タイトル・本文・コメントの検索。関数名、DBL_EPSILON、symmetric、antisymmetric、near-symmetric、small weights 等。コミット検索は3語組。

**資料の区分**　未確認。二次記録（照会条件・号数・件数・対象資料リスト）

**支える主張と仮定**　数学4資料、SciPy 15票・リリースノート8版等の読取り記録で、1D の等号と両向きの欠落・追加を一緒に示す直接の訂正は未特定。別の読取りで #23631 の補間図や #11661 の長さ1の鏡映も対象を区別した。

**適用外・注意**　索引外・別名・scipy-dev の全議論・標準パッケージ取込み以前の履歴・各配布版は未確認。公表の初出や同様の報告の不存在は結論できない。

## 原文を再照合する条件

古典の PDF は記載の指紋と一致する版の該当頁で式を確認できる。版番号のない HTML は保存日と式・アンカーを照合する。Karp の頁番号を確定するには該当版の問題表の原文が要る。issue と PR は更新日時と本文指紋、SciPy は配布物の版とメンバー指紋で識別する。リンクは各記録の取得先である。
