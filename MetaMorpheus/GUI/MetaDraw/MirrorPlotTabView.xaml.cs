using GuiFunctions;
using GuiFunctions.MetaDraw;

namespace MetaMorpheusGUI
{
    public partial class MirrorPlotTabView : System.Windows.Controls.UserControl
    {
        public MirrorPlotTabView()
        {
            InitializeComponent();

            MirrorPlotView.DataContextChanged += (s, e) =>
            {
                if (DataContext is MirrorPlotTabViewModel vm)
                {
                    vm.MirrorPlotView = MirrorPlotView;
                    vm.MirrorPlotExportElement = MirrorPlotExportPanel;
                    vm.TopCanvasExport = TopSequenceCanvas;
                    vm.BottomCanvasExport = BottomSequenceCanvas;
                }
            };
        }
    }
}
