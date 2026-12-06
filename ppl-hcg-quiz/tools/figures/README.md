# 解説図の作図コード

## 元コードと再構築コード

- `glider_outline.py`: 第3稿で作成した共通滑空機の元コード（上面、側面、正面）。`glider-three-view.svg` はその時の図。
- `common.py`, `standard_atmosphere.py`, `aerodynamics.py`, `flight_mechanics.py`, `flight_instruments.py`, `weight_and_balance.py`, `generate.py`: v1.1.2で再構築したコード。過去の個別図の元コードは取得できなかったため、承認図に基づいて近い模式図を生成する。個々の座標やラベルの配置は同一ではない。
- 正式な公開図は `explanation-fig/` 内の承認済みHTMLから抽出した20 PNG（2026年6月版15図、2024年8月版の新規5図）。再生成した図と混同しない。
- v1.1.3で追加した `boundary_layer`, `boundary_layer_separation`, `wing_geometry`（aerodynamics.py）、`maccready_ring`, `airspeed_indicator_markings`（flight_instruments.py）は実際に2024年8月版の作図に使用したコードをFigureを返す関数へ整理したもの。元の数値モデル・描画設定を保持する。フォント等の環境差でPNGが完全一致するとは限らない。

## 作図

リポジトリルートから実行:

```powershell
python -m pip install -r tools/requirements.txt
python tools/figures/generate.py --help
python tools/figures/generate.py
python tools/figures/generate.py --figure glider-polar --output authoring/generated-figures
```

22種類のPNGとSVGを生成する。公開図と異なる出力先に生成する。フォントは日本語に対応するフォントを自動探索し、必要に応じて環境変数 `PPL_QUIZ_FONT` にフォントファミリー名を設定する。フォントファイルは同梱しない。SVGはフォント環境差を抑えるため文字をパスとして出力する。

## 再利用

共通滑空機 `draw_glider(ax, view, origin=(0,0), scale=1, rotation=0, aileron_colors=None, lw=.95)` はMatplotlibのAxesに描く。機体形状・向き・単位はモジュール先頭のドキュメント参照。図は一般的な15 m級滑空機の模式形状であり、特定の機種の寸法や性能を示さない。各関数はFigureを返し、生成スクリプトでファイルに書き出す。数値モデルは仮定を明記し、標準大気モデル以外は教育用の例示値である。各再生成図について、利用先の問題との整合性と画像表示をレビューしてから承認原稿に取り込むこと。
