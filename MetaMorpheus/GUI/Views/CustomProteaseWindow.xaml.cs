using GuiFunctions;
using System.Windows;

namespace MetaMorpheusGUI
{
    /// <summary>
    /// Interaction logic for CustomProteaseWindow.xaml
    /// </summary>
    public partial class CustomProteaseWindow : Window
    {
        public CustomProteaseWindow()
        {
            InitializeComponent();
            var viewModel = new CustomProteaseViewModel();
            viewModel.RequestClose += (sender, succeeded) => DialogResult = succeeded;
            DataContext = viewModel;
        }
    }
}
