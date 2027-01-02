.. highlight:: none

recalcvec.dat
~~~~~~~~~~~~~

基底状態Lanczos計算またはshifted BiCGによるスペクトル計算を継続するための
ベクトルを、MPIランクごとのバイナリファイルに保存します。

ファイル名
^^^^^^^^^^

-  ``##_recalcvec_rank_$$.dat``

``##`` はModParaファイルの ``CDataFileHead``、``$$`` はMPIランク番号です。

ファイル形式
^^^^^^^^^^^^

基底状態Lanczos法では次の内容を保存します。

::

    unsigned long step;
    unsigned long local_size;
    complex double v0[local_size + 1];
    complex double v1[local_size + 1];

2個のヘッダ値を個別に書き、その後にLanczosベクトル2本を書きます。
各ベクトルの添字0は計算には使用しません。

shifted BiCGでは別のlegacy payloadを保存します。

::

    int step_or_status;
    unsigned long local_size;
    complex double residual[local_size + 1];
    complex double old_residual[local_size + 1];
    complex double shadow_residual[local_size + 1];
    complex double old_shadow_residual[local_size + 1];

バイナリ表現は環境に依存します。リスタート時のMPIプロセス数と各ランクの
ベクトル次元は、保存時と一致させる必要があります。

BiCGのスペクトル計算では、``CalcSpec`` = 3, 5 が(収束したとき、または
``Lanczos_max`` で停止したときに)書き出し、4, 5 が読み込みます。モード4はファイルを
変更しません。``step_or_status`` はソルバーが返した反復数で、収束した場合も ``Lanczos_max`` で
止まった場合も負の値になります。使われるのは絶対値(保存した反復数)だけです。
この絶対値は全プロセスで同じで、``##_TMComponents.dat`` の反復数と一致している
必要があります。一部のプロセスでファイルがない場合、``local_size`` が異なる場合、
ファイルが途中で切れている場合はエラーになります。励起状態(右辺ベクトルであり、
射影のbraでもある)は保存されるベクトルに含まれないため、モード4・5は元の計算の
固有ベクトルと励起演算子から再構築します。
:ref:`CalcModファイル <Subsec:calcmod>` の ``CalcSpec`` を参照してください。

.. raw:: latex

   \newpage
